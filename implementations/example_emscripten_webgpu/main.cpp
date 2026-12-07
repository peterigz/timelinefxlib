//TimelineFX example: Emscripten + browser WebGPU through emdawnwebgpu, with an HDR bloom and Reinhard extended tonemap pass, see ../README.md

#include <emscripten/emscripten.h>
#include <emscripten/html5.h>
#include <webgpu/webgpu.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "timelinefx.h"
#include "tfx_impl_common.h"
#include "tfx_impl_webgpu.h"
#include "example_scene.h"

#ifndef TFX_EXAMPLE_ROOT
#define TFX_EXAMPLE_ROOT "/assets"
#endif
#define EXAMPLE_LIBRARY_PATH TFX_EXAMPLE_ROOT "/example.tfx"
#define EXAMPLE_SECOND_LIBRARY_PATH TFX_EXAMPLE_ROOT "/example_second.tfx"
#define EXAMPLE_SPRITE_DATA_PATH TFX_EXAMPLE_ROOT "/example.tfxsd"
#ifndef TFX_EXAMPLE_SHADER_FOLDER
#define TFX_EXAMPLE_SHADER_FOLDER "/shaders"
#endif
#define EXAMPLE_FEATURES (example_scene_feature_ribbons | example_scene_feature_gpu_simulation | example_scene_feature_baked)

#define EXAMPLE_MEMORY_POOL_SIZE (32ull * 1024ull * 1024ull)
#define EXAMPLE_HDR_FORMAT WGPUTextureFormat_RGBA16Float
#define EXAMPLE_DEPTH_FORMAT WGPUTextureFormat_Depth32Float
#define EXAMPLE_BLOOM_MIP_COUNT 5
#define EXAMPLE_POSTFX_UNIFORM_BLOCK_SIZE 256u
#define EXAMPLE_POSTFX_UNIFORM_BLOCKS 12u
#define EXAMPLE_MAX_FRAME_MILLISECONDS 250.0

//Mirrors PostfxUniforms in example_postfx_wgsl
typedef struct example_postfx_uniforms_s {
	float texel_size[2];
	float threshold;
	float knee;
	float bloom_strength;
	float exposure;
	float white_point;
	uint32_t tonemap_enabled;
} example_postfx_uniforms_t;

static_assert(sizeof(example_postfx_uniforms_t) == 32, "example_postfx_uniforms_t must match PostfxUniforms in example_postfx_wgsl");

//HDR target, half-res mipmapped bloom chain, and fullscreen bloom/tonemap pipelines owned by this browser host
typedef struct example_postfx_s {
	WGPUSampler linear_sampler;
	WGPUBindGroupLayout single_texture_layout;
	WGPUBindGroupLayout composite_layout;
	WGPURenderPipeline downsample_pipeline;
	WGPURenderPipeline upsample_pipeline;
	WGPURenderPipeline composite_pipeline;
	WGPUBuffer uniforms;
	unsigned char uniform_staging[EXAMPLE_POSTFX_UNIFORM_BLOCKS * EXAMPLE_POSTFX_UNIFORM_BLOCK_SIZE];

	WGPUTexture hdr_texture;
	WGPUTextureView hdr_view;
	WGPUTexture bloom_texture;
	WGPUTextureView bloom_mip_views[EXAMPLE_BLOOM_MIP_COUNT];
	WGPUBindGroup downsample_bind_groups[EXAMPLE_BLOOM_MIP_COUNT];
	WGPUBindGroup upsample_bind_groups[EXAMPLE_BLOOM_MIP_COUNT];
	WGPUBindGroup composite_bind_group;
	uint32_t mip_widths[EXAMPLE_BLOOM_MIP_COUNT];
	uint32_t mip_heights[EXAMPLE_BLOOM_MIP_COUNT];
	uint32_t mip_count;

	bool bloom_enabled;
	float bloom_threshold;
	float bloom_knee;
	float bloom_strength;
	float exposure;
	float white_point;
} example_postfx_t;

typedef struct example_s {
	WGPUInstance instance;
	WGPUSurface surface;
	WGPUAdapter adapter;
	WGPUDevice device;
	WGPUQueue queue;
	WGPUTextureFormat color_format;
	uint32_t width;					//The size the surface and offscreen targets were last configured at
	uint32_t height;
	WGPUTexture depth_texture;
	WGPUTextureView depth_view;
	bool surface_stale;
	bool device_lost;
	bool main_loop_running;
	char adapter_name[128];

	double updates_per_second;
	bool test_debug_output;
	double last_time;
	double title_timer;
	unsigned int frame_count;
	unsigned int last_fps;

	example_postfx_t postfx;
	tfx_impl_webgpu_t renderer;
	example_scene_t scene;
} example_t;

static example_t example;

//Fullscreen triangle vertex shader plus Jimenez 13-tap bloom downsample, 4-tap tent upsample, and Reinhard extended tonemap
static const char *example_postfx_wgsl =
	"struct PostfxUniforms {\n"
	"	texel_size : vec2<f32>,\n"
	"	threshold : f32,\n"
	"	knee : f32,\n"
	"	bloom_strength : f32,\n"
	"	exposure : f32,\n"
	"	white_point : f32,\n"
	"	tonemap_enabled : u32,\n"
	"};\n"
	"struct FullscreenOutput {\n"
	"	@builtin(position) position : vec4<f32>,\n"
	"	@location(0) uv : vec2<f32>,\n"
	"};\n"
	"@group(0) @binding(0) var source_texture : texture_2d<f32>;\n"
	"@group(0) @binding(1) var linear_sampler : sampler;\n"
	"@group(0) @binding(2) var<uniform> params : PostfxUniforms;\n"
	"@group(0) @binding(3) var bloom_texture : texture_2d<f32>;\n"
	"@vertex fn example_fullscreen_vertex(@builtin(vertex_index) vertex_index : u32) -> FullscreenOutput {\n"
	"	var positions = array<vec2<f32>, 3>(vec2<f32>(-1.0, -1.0), vec2<f32>(3.0, -1.0), vec2<f32>(-1.0, 3.0));\n"
	"	let clip = positions[vertex_index];\n"
	"	var output : FullscreenOutput;\n"
	"	output.position = vec4<f32>(clip, 0.0, 1.0);\n"
	"	output.uv = vec2<f32>((clip.x + 1.0) * 0.5, (1.0 - clip.y) * 0.5);\n"
	"	return output;\n"
	"}\n"
	"fn example_bloom_threshold(color : vec3<f32>, threshold : f32, knee : f32) -> vec3<f32> {\n"
	"	let positive = max(color, vec3<f32>(0.0));\n"
	"	let brightness = max(positive.r, max(positive.g, positive.b));\n"
	"	var soft = clamp(brightness - threshold + knee, 0.0, 2.0 * knee);\n"
	"	soft = (soft * soft) / (4.0 * knee + 0.00001);\n"
	"	let contribution = max(soft, brightness - threshold) / max(brightness, 0.00001);\n"
	"	return positive * max(contribution, 0.0);\n"
	"}\n"
	"fn example_sample_source(uv : vec2<f32>) -> vec3<f32> {\n"
	"	let sample_rgb = max(textureSample(source_texture, linear_sampler, uv).rgb, vec3<f32>(0.0));\n"
	"	if (params.threshold > 0.0) {\n"
	"		return example_bloom_threshold(sample_rgb, params.threshold, params.knee);\n"
	"	}\n"
	"	return sample_rgb;\n"
	"}\n"
	"@fragment fn example_bloom_downsample_fragment(input : FullscreenOutput) -> @location(0) vec4<f32> {\n"
	"	let texel_x = params.texel_size.x;\n"
	"	let texel_y = params.texel_size.y;\n"
	"	let uv = input.uv;\n"
	"	let outer_a = example_sample_source(vec2<f32>(uv.x - 2.0 * texel_x, uv.y + 2.0 * texel_y));\n"
	"	let outer_b = example_sample_source(vec2<f32>(uv.x, uv.y + 2.0 * texel_y));\n"
	"	let outer_c = example_sample_source(vec2<f32>(uv.x + 2.0 * texel_x, uv.y + 2.0 * texel_y));\n"
	"	let outer_d = example_sample_source(vec2<f32>(uv.x - 2.0 * texel_x, uv.y));\n"
	"	let center_e = example_sample_source(uv);\n"
	"	let outer_f = example_sample_source(vec2<f32>(uv.x + 2.0 * texel_x, uv.y));\n"
	"	let outer_g = example_sample_source(vec2<f32>(uv.x - 2.0 * texel_x, uv.y - 2.0 * texel_y));\n"
	"	let outer_h = example_sample_source(vec2<f32>(uv.x, uv.y - 2.0 * texel_y));\n"
	"	let outer_i = example_sample_source(vec2<f32>(uv.x + 2.0 * texel_x, uv.y - 2.0 * texel_y));\n"
	"	let inner_j = example_sample_source(vec2<f32>(uv.x - texel_x, uv.y + texel_y));\n"
	"	let inner_k = example_sample_source(vec2<f32>(uv.x + texel_x, uv.y + texel_y));\n"
	"	let inner_l = example_sample_source(vec2<f32>(uv.x - texel_x, uv.y - texel_y));\n"
	"	let inner_m = example_sample_source(vec2<f32>(uv.x + texel_x, uv.y - texel_y));\n"
	"	var result = center_e * 0.125;\n"
	"	result += (outer_a + outer_c + outer_g + outer_i) * 0.03125;\n"
	"	result += (outer_b + outer_d + outer_f + outer_h) * 0.0625;\n"
	"	result += (inner_j + inner_k + inner_l + inner_m) * 0.125;\n"
	"	return vec4<f32>(result, 1.0);\n"
	"}\n"
	"@fragment fn example_bloom_upsample_fragment(input : FullscreenOutput) -> @location(0) vec4<f32> {\n"
	"	let offset = params.texel_size * 0.75;\n"
	"	var tent = textureSample(source_texture, linear_sampler, input.uv - offset).rgb;\n"
	"	tent += textureSample(source_texture, linear_sampler, input.uv + offset).rgb;\n"
	"	tent += textureSample(source_texture, linear_sampler, input.uv + vec2<f32>(offset.x, -offset.y)).rgb;\n"
	"	tent += textureSample(source_texture, linear_sampler, input.uv + vec2<f32>(-offset.x, offset.y)).rgb;\n"
	"	return vec4<f32>(tent * 0.25, 0.0);\n"
	"}\n"
	"@fragment fn example_composite_tonemap_fragment(input : FullscreenOutput) -> @location(0) vec4<f32> {\n"
	"	let hdr = max(textureSample(source_texture, linear_sampler, input.uv).rgb, vec3<f32>(0.0));\n"
	"	if (params.tonemap_enabled == 0u) {\n"
	"		return vec4<f32>(clamp(hdr, vec3<f32>(0.0), vec3<f32>(1.0)), 1.0);\n"
	"	}\n"
	"	let offset = params.texel_size * 0.75;\n"
	"	var bloom = textureSample(bloom_texture, linear_sampler, input.uv - offset).rgb;\n"
	"	bloom += textureSample(bloom_texture, linear_sampler, input.uv + offset).rgb;\n"
	"	bloom += textureSample(bloom_texture, linear_sampler, input.uv + vec2<f32>(offset.x, -offset.y)).rgb;\n"
	"	bloom += textureSample(bloom_texture, linear_sampler, input.uv + vec2<f32>(-offset.x, offset.y)).rgb;\n"
	"	let combined = hdr + max(bloom * 0.25, vec3<f32>(0.0)) * params.bloom_strength;\n"
	"	let exposed = combined * params.exposure;\n"
	"	let white_point_squared = params.white_point * params.white_point;\n"
	"	let mapped = (exposed * (1.0 + exposed / white_point_squared)) / (1.0 + exposed);\n"
	"	return vec4<f32>(clamp(mapped, vec3<f32>(0.0), vec3<f32>(1.0)), 1.0);\n"
	"}\n";

static WGPUStringView ExampleString(const char *text) {
	WGPUStringView view = { text, WGPU_STRLEN };
	return view;
}

static void SetStatusText(const char *text) {
	EM_ASM({
		var element = document.getElementById("status");
		if (element) {
			element.textContent = UTF8ToString($0);
		}
	}, text);
}

static void ShowFallbackMessage(const char *text) {
	printf("%s\n", text);
	EM_ASM({
		var message = UTF8ToString($0);
		var fallback = document.getElementById("fallback");
		if (fallback) {
			fallback.textContent = message;
			fallback.style.display = "flex";
		}
		var status = document.getElementById("status");
		if (status) {
			status.textContent = message;
		}
	}, text);
}

static bool QueryFlagEnabled(const char *name) {
	return EM_ASM_INT({
		var params = new URLSearchParams(window.location.search);
		var value = params.get(UTF8ToString($0));
		return (value !== null && value !== "0" && value !== "false") ? 1 : 0;
	}, name) != 0;
}

static double QueryDoubleParam(const char *name) {
	return EM_ASM_DOUBLE({
		var params = new URLSearchParams(window.location.search);
		var value = parseFloat(params.get(UTF8ToString($0)));
		return isFinite(value) && value > 0.0 ? value : 0.0;
	}, name);
}

static void UncapturedErrorCallback(WGPUDevice const *device, WGPUErrorType type, WGPUStringView message, void *userdata1, void *userdata2) {
	(void)device; (void)userdata1; (void)userdata2;
	printf("WebGPU %s error: %.*s\n", type == WGPUErrorType_Validation ? "validation" : type == WGPUErrorType_OutOfMemory ? "out of memory" : "internal",
		(int)message.length, message.data ? message.data : "");
}

static void DeviceLostCallback(WGPUDevice const *device, WGPUDeviceLostReason reason, WGPUStringView message, void *userdata1, void *userdata2) {
	(void)device; (void)userdata2;
	example_t *state = (example_t *)userdata1;
	if (state) {
		state->device_lost = true;
		if (state->main_loop_running) {
			state->main_loop_running = false;
			emscripten_cancel_main_loop();
		}
	}
	if (reason != WGPUDeviceLostReason_Destroyed && reason != WGPUDeviceLostReason_CallbackCancelled) {
		char buffer[512];
		snprintf(buffer, sizeof(buffer), "The WebGPU device was lost: %.*s", (int)message.length, message.data ? message.data : "");
		ShowFallbackMessage(buffer);
	}
}

static void UpdateHud(example_t *state, unsigned int frames_per_second);

static EM_BOOL KeyDownCallback(int event_type, const EmscriptenKeyboardEvent *event, void *userdata) {
	(void)event_type;
	example_t *state = (example_t *)userdata;
	if (event->repeat || event->ctrlKey || event->metaKey || event->altKey) {
		return EM_FALSE;
	}
	if (strcmp(event->code, "Space") == 0) {
		example_scene_Burst(&state->scene);
		return EM_TRUE;
	} else if (strcmp(event->code, "KeyO") == 0) {
		example_scene_ToggleOrbit(&state->scene);
		return EM_TRUE;
	} else if (strcmp(event->code, "KeyL") == 0) {
		example_scene_ReloadSecondLibrary(&state->scene);
		return EM_TRUE;
	} else if (strcmp(event->code, "KeyT") == 0) {
		example_scene_ToggleTrails(&state->scene);
		return EM_TRUE;
	} else if (strcmp(event->code, "KeyB") == 0) {
		state->postfx.bloom_enabled = !state->postfx.bloom_enabled;
		if (!state->device_lost && state->scene.stage) {
			UpdateHud(state, state->last_fps);
		}
		return EM_TRUE;
	}
	return EM_FALSE;
}

static EM_BOOL WheelCallback(int event_type, const EmscriptenWheelEvent *event, void *userdata) {
	(void)event_type;
	example_t *state = (example_t *)userdata;
	if (event->deltaY != 0.0) {
		example_scene_Zoom(&state->scene, event->deltaY < 0.0 ? 1.f : -1.f);
	}
	return EM_TRUE;
}

static void ReleasePostfxTargets(example_postfx_t *postfx) {
	if (postfx->composite_bind_group) {
		wgpuBindGroupRelease(postfx->composite_bind_group);
		postfx->composite_bind_group = NULL;
	}
	for (uint32_t mip = 0; mip != EXAMPLE_BLOOM_MIP_COUNT; ++mip) {
		if (postfx->downsample_bind_groups[mip]) {
			wgpuBindGroupRelease(postfx->downsample_bind_groups[mip]);
			postfx->downsample_bind_groups[mip] = NULL;
		}
		if (postfx->upsample_bind_groups[mip]) {
			wgpuBindGroupRelease(postfx->upsample_bind_groups[mip]);
			postfx->upsample_bind_groups[mip] = NULL;
		}
		if (postfx->bloom_mip_views[mip]) {
			wgpuTextureViewRelease(postfx->bloom_mip_views[mip]);
			postfx->bloom_mip_views[mip] = NULL;
		}
	}
	if (postfx->bloom_texture) {
		wgpuTextureRelease(postfx->bloom_texture);
		postfx->bloom_texture = NULL;
	}
	if (postfx->hdr_view) {
		wgpuTextureViewRelease(postfx->hdr_view);
		postfx->hdr_view = NULL;
	}
	if (postfx->hdr_texture) {
		wgpuTextureRelease(postfx->hdr_texture);
		postfx->hdr_texture = NULL;
	}
	postfx->mip_count = 0;
}

static void ReleasePostfx(example_postfx_t *postfx) {
	ReleasePostfxTargets(postfx);
	if (postfx->downsample_pipeline) wgpuRenderPipelineRelease(postfx->downsample_pipeline);
	if (postfx->upsample_pipeline) wgpuRenderPipelineRelease(postfx->upsample_pipeline);
	if (postfx->composite_pipeline) wgpuRenderPipelineRelease(postfx->composite_pipeline);
	if (postfx->single_texture_layout) wgpuBindGroupLayoutRelease(postfx->single_texture_layout);
	if (postfx->composite_layout) wgpuBindGroupLayoutRelease(postfx->composite_layout);
	if (postfx->uniforms) wgpuBufferRelease(postfx->uniforms);
	if (postfx->linear_sampler) wgpuSamplerRelease(postfx->linear_sampler);
	memset(postfx, 0, sizeof(example_postfx_t));
}

static bool InitPostfxPipelines(example_t *state) {
	example_postfx_t *postfx = &state->postfx;
	//Matches TFXEditor's default preview post-processing (white_point 1.0 preserves [0, 1] brightness)
	postfx->bloom_enabled = true;
	postfx->bloom_threshold = 1.0f;
	postfx->bloom_knee = 0.5f;
	postfx->bloom_strength = 0.4f;
	postfx->exposure = 1.0f;
	postfx->white_point = 1.0f;

	WGPUSamplerDescriptor sampler_descriptor = WGPU_SAMPLER_DESCRIPTOR_INIT;
	sampler_descriptor.magFilter = WGPUFilterMode_Linear;
	sampler_descriptor.minFilter = WGPUFilterMode_Linear;
	sampler_descriptor.mipmapFilter = WGPUMipmapFilterMode_Linear;
	sampler_descriptor.addressModeU = WGPUAddressMode_ClampToEdge;
	sampler_descriptor.addressModeV = WGPUAddressMode_ClampToEdge;
	postfx->linear_sampler = wgpuDeviceCreateSampler(state->device, &sampler_descriptor);

	WGPUBufferDescriptor uniform_descriptor = WGPU_BUFFER_DESCRIPTOR_INIT;
	uniform_descriptor.usage = WGPUBufferUsage_Uniform | WGPUBufferUsage_CopyDst;
	uniform_descriptor.size = EXAMPLE_POSTFX_UNIFORM_BLOCKS * EXAMPLE_POSTFX_UNIFORM_BLOCK_SIZE;
	postfx->uniforms = wgpuDeviceCreateBuffer(state->device, &uniform_descriptor);

	WGPUBindGroupLayoutEntry entries[4];
	entries[0] = WGPU_BIND_GROUP_LAYOUT_ENTRY_INIT;
	entries[0].binding = 0;
	entries[0].visibility = WGPUShaderStage_Fragment;
	entries[0].texture.sampleType = WGPUTextureSampleType_Float;
	entries[0].texture.viewDimension = WGPUTextureViewDimension_2D;

	entries[1] = WGPU_BIND_GROUP_LAYOUT_ENTRY_INIT;
	entries[1].binding = 1;
	entries[1].visibility = WGPUShaderStage_Fragment;
	entries[1].sampler.type = WGPUSamplerBindingType_Filtering;

	entries[2] = WGPU_BIND_GROUP_LAYOUT_ENTRY_INIT;
	entries[2].binding = 2;
	entries[2].visibility = WGPUShaderStage_Fragment;
	entries[2].buffer.type = WGPUBufferBindingType_Uniform;
	entries[2].buffer.hasDynamicOffset = true;
	entries[2].buffer.minBindingSize = sizeof(example_postfx_uniforms_t);

	entries[3] = entries[0];
	entries[3].binding = 3;

	WGPUBindGroupLayoutDescriptor single_layout_descriptor = WGPU_BIND_GROUP_LAYOUT_DESCRIPTOR_INIT;
	single_layout_descriptor.entryCount = 3;
	single_layout_descriptor.entries = entries;
	postfx->single_texture_layout = wgpuDeviceCreateBindGroupLayout(state->device, &single_layout_descriptor);

	WGPUBindGroupLayoutDescriptor composite_layout_descriptor = WGPU_BIND_GROUP_LAYOUT_DESCRIPTOR_INIT;
	composite_layout_descriptor.entryCount = 4;
	composite_layout_descriptor.entries = entries;
	postfx->composite_layout = wgpuDeviceCreateBindGroupLayout(state->device, &composite_layout_descriptor);

	WGPUShaderSourceWGSL source = WGPU_SHADER_SOURCE_WGSL_INIT;
	source.code = ExampleString(example_postfx_wgsl);
	WGPUShaderModuleDescriptor module_descriptor = WGPU_SHADER_MODULE_DESCRIPTOR_INIT;
	module_descriptor.nextInChain = &source.chain;
	module_descriptor.label = ExampleString("example_postfx");
	WGPUShaderModule module = wgpuDeviceCreateShaderModule(state->device, &module_descriptor);
	if (!module || !postfx->linear_sampler || !postfx->uniforms || !postfx->single_texture_layout || !postfx->composite_layout) {
		if (module) wgpuShaderModuleRelease(module);
		return false;
	}

	WGPUPipelineLayoutDescriptor single_pipeline_layout_descriptor = WGPU_PIPELINE_LAYOUT_DESCRIPTOR_INIT;
	single_pipeline_layout_descriptor.bindGroupLayoutCount = 1;
	single_pipeline_layout_descriptor.bindGroupLayouts = &postfx->single_texture_layout;
	WGPUPipelineLayout single_pipeline_layout = wgpuDeviceCreatePipelineLayout(state->device, &single_pipeline_layout_descriptor);

	WGPUPipelineLayoutDescriptor composite_pipeline_layout_descriptor = WGPU_PIPELINE_LAYOUT_DESCRIPTOR_INIT;
	composite_pipeline_layout_descriptor.bindGroupLayoutCount = 1;
	composite_pipeline_layout_descriptor.bindGroupLayouts = &postfx->composite_layout;
	WGPUPipelineLayout composite_pipeline_layout = wgpuDeviceCreatePipelineLayout(state->device, &composite_pipeline_layout_descriptor);
	if (!single_pipeline_layout || !composite_pipeline_layout) {
		if (single_pipeline_layout) wgpuPipelineLayoutRelease(single_pipeline_layout);
		if (composite_pipeline_layout) wgpuPipelineLayoutRelease(composite_pipeline_layout);
		wgpuShaderModuleRelease(module);
		return false;
	}

	WGPUColorTargetState hdr_target = WGPU_COLOR_TARGET_STATE_INIT;
	hdr_target.format = EXAMPLE_HDR_FORMAT;
	WGPUFragmentState fragment = WGPU_FRAGMENT_STATE_INIT;
	fragment.module = module;
	fragment.entryPoint = ExampleString("example_bloom_downsample_fragment");
	fragment.targetCount = 1;
	fragment.targets = &hdr_target;
	WGPURenderPipelineDescriptor pipeline_descriptor = WGPU_RENDER_PIPELINE_DESCRIPTOR_INIT;
	pipeline_descriptor.label = ExampleString("example_bloom_downsample");
	pipeline_descriptor.layout = single_pipeline_layout;
	pipeline_descriptor.vertex.module = module;
	pipeline_descriptor.vertex.entryPoint = ExampleString("example_fullscreen_vertex");
	pipeline_descriptor.primitive.topology = WGPUPrimitiveTopology_TriangleList;
	pipeline_descriptor.primitive.cullMode = WGPUCullMode_None;
	pipeline_descriptor.fragment = &fragment;
	postfx->downsample_pipeline = wgpuDeviceCreateRenderPipeline(state->device, &pipeline_descriptor);

	WGPUBlendState additive_blend = WGPU_BLEND_STATE_INIT;
	additive_blend.color.operation = WGPUBlendOperation_Add;
	additive_blend.color.srcFactor = WGPUBlendFactor_One;
	additive_blend.color.dstFactor = WGPUBlendFactor_One;
	additive_blend.alpha = additive_blend.color;
	hdr_target.blend = &additive_blend;
	fragment.entryPoint = ExampleString("example_bloom_upsample_fragment");
	pipeline_descriptor.label = ExampleString("example_bloom_upsample");
	postfx->upsample_pipeline = wgpuDeviceCreateRenderPipeline(state->device, &pipeline_descriptor);

	WGPUColorTargetState swapchain_target = WGPU_COLOR_TARGET_STATE_INIT;
	swapchain_target.format = state->color_format;
	fragment.targets = &swapchain_target;
	fragment.entryPoint = ExampleString("example_composite_tonemap_fragment");
	pipeline_descriptor.label = ExampleString("example_composite_tonemap");
	pipeline_descriptor.layout = composite_pipeline_layout;
	postfx->composite_pipeline = wgpuDeviceCreateRenderPipeline(state->device, &pipeline_descriptor);

	wgpuPipelineLayoutRelease(single_pipeline_layout);
	wgpuPipelineLayoutRelease(composite_pipeline_layout);
	wgpuShaderModuleRelease(module);
	return postfx->downsample_pipeline && postfx->upsample_pipeline && postfx->composite_pipeline;
}

static WGPUBindGroup CreateSingleTextureBindGroup(example_t *state, WGPUTextureView source_view) {
	WGPUBindGroupEntry entries[3];
	entries[0] = WGPU_BIND_GROUP_ENTRY_INIT;
	entries[0].binding = 0;
	entries[0].textureView = source_view;
	entries[1] = WGPU_BIND_GROUP_ENTRY_INIT;
	entries[1].binding = 1;
	entries[1].sampler = state->postfx.linear_sampler;
	entries[2] = WGPU_BIND_GROUP_ENTRY_INIT;
	entries[2].binding = 2;
	entries[2].buffer = state->postfx.uniforms;
	entries[2].size = sizeof(example_postfx_uniforms_t);
	WGPUBindGroupDescriptor descriptor = WGPU_BIND_GROUP_DESCRIPTOR_INIT;
	descriptor.layout = state->postfx.single_texture_layout;
	descriptor.entryCount = 3;
	descriptor.entries = entries;
	return wgpuDeviceCreateBindGroup(state->device, &descriptor);
}

static bool ResizePostfxTargets(example_t *state, uint32_t width, uint32_t height) {
	example_postfx_t *postfx = &state->postfx;
	ReleasePostfxTargets(postfx);

	WGPUTextureDescriptor hdr_descriptor = WGPU_TEXTURE_DESCRIPTOR_INIT;
	hdr_descriptor.usage = WGPUTextureUsage_RenderAttachment | WGPUTextureUsage_TextureBinding;
	hdr_descriptor.dimension = WGPUTextureDimension_2D;
	hdr_descriptor.size.width = width;
	hdr_descriptor.size.height = height;
	hdr_descriptor.format = EXAMPLE_HDR_FORMAT;
	postfx->hdr_texture = wgpuDeviceCreateTexture(state->device, &hdr_descriptor);
	postfx->hdr_view = postfx->hdr_texture ? wgpuTextureCreateView(postfx->hdr_texture, NULL) : NULL;
	if (!postfx->hdr_view) {
		ReleasePostfxTargets(postfx);
		return false;
	}

	uint32_t bloom_width = width > 1 ? width / 2 : 1;
	uint32_t bloom_height = height > 1 ? height / 2 : 1;
	uint32_t max_side = bloom_width > bloom_height ? bloom_width : bloom_height;
	uint32_t max_mips = 1;
	while ((max_side >> max_mips) > 0) {
		max_mips++;
	}
	postfx->mip_count = max_mips < EXAMPLE_BLOOM_MIP_COUNT ? max_mips : EXAMPLE_BLOOM_MIP_COUNT;

	WGPUTextureDescriptor bloom_descriptor = WGPU_TEXTURE_DESCRIPTOR_INIT;
	bloom_descriptor.usage = WGPUTextureUsage_RenderAttachment | WGPUTextureUsage_TextureBinding;
	bloom_descriptor.dimension = WGPUTextureDimension_2D;
	bloom_descriptor.size.width = bloom_width;
	bloom_descriptor.size.height = bloom_height;
	bloom_descriptor.mipLevelCount = postfx->mip_count;
	bloom_descriptor.format = EXAMPLE_HDR_FORMAT;
	postfx->bloom_texture = wgpuDeviceCreateTexture(state->device, &bloom_descriptor);
	if (!postfx->bloom_texture) {
		ReleasePostfxTargets(postfx);
		return false;
	}

	for (uint32_t mip = 0; mip != postfx->mip_count; ++mip) {
		postfx->mip_widths[mip] = (bloom_width >> mip) > 0 ? (bloom_width >> mip) : 1;
		postfx->mip_heights[mip] = (bloom_height >> mip) > 0 ? (bloom_height >> mip) : 1;
		WGPUTextureViewDescriptor view_descriptor = WGPU_TEXTURE_VIEW_DESCRIPTOR_INIT;
		view_descriptor.format = EXAMPLE_HDR_FORMAT;
		view_descriptor.dimension = WGPUTextureViewDimension_2D;
		view_descriptor.baseMipLevel = mip;
		view_descriptor.mipLevelCount = 1;
		view_descriptor.arrayLayerCount = 1;
		view_descriptor.aspect = WGPUTextureAspect_All;
		postfx->bloom_mip_views[mip] = wgpuTextureCreateView(postfx->bloom_texture, &view_descriptor);
		if (!postfx->bloom_mip_views[mip]) {
			ReleasePostfxTargets(postfx);
			return false;
		}
	}

	//Downsample reads hdr for mip 0 and mip - 1 for each smaller mip; upsample reads mip + 1
	postfx->downsample_bind_groups[0] = CreateSingleTextureBindGroup(state, postfx->hdr_view);
	if (!postfx->downsample_bind_groups[0]) {
		ReleasePostfxTargets(postfx);
		return false;
	}
	for (uint32_t mip = 1; mip != postfx->mip_count; ++mip) {
		postfx->downsample_bind_groups[mip] = CreateSingleTextureBindGroup(state, postfx->bloom_mip_views[mip - 1]);
		postfx->upsample_bind_groups[mip - 1] = CreateSingleTextureBindGroup(state, postfx->bloom_mip_views[mip]);
		if (!postfx->downsample_bind_groups[mip] || !postfx->upsample_bind_groups[mip - 1]) {
			ReleasePostfxTargets(postfx);
			return false;
		}
	}

	WGPUBindGroupEntry composite_entries[4];
	composite_entries[0] = WGPU_BIND_GROUP_ENTRY_INIT;
	composite_entries[0].binding = 0;
	composite_entries[0].textureView = postfx->hdr_view;
	composite_entries[1] = WGPU_BIND_GROUP_ENTRY_INIT;
	composite_entries[1].binding = 1;
	composite_entries[1].sampler = postfx->linear_sampler;
	composite_entries[2] = WGPU_BIND_GROUP_ENTRY_INIT;
	composite_entries[2].binding = 2;
	composite_entries[2].buffer = postfx->uniforms;
	composite_entries[2].size = sizeof(example_postfx_uniforms_t);
	composite_entries[3] = WGPU_BIND_GROUP_ENTRY_INIT;
	composite_entries[3].binding = 3;
	composite_entries[3].textureView = postfx->bloom_mip_views[0];
	WGPUBindGroupDescriptor composite_descriptor = WGPU_BIND_GROUP_DESCRIPTOR_INIT;
	composite_descriptor.layout = postfx->composite_layout;
	composite_descriptor.entryCount = 4;
	composite_descriptor.entries = composite_entries;
	postfx->composite_bind_group = wgpuDeviceCreateBindGroup(state->device, &composite_descriptor);
	if (!postfx->composite_bind_group) {
		ReleasePostfxTargets(postfx);
		return false;
	}
	return true;
}

static void ReleaseDepth(example_t *state) {
	if (state->depth_view) wgpuTextureViewRelease(state->depth_view);
	if (state->depth_texture) wgpuTextureRelease(state->depth_texture);
	state->depth_view = NULL;
	state->depth_texture = NULL;
}

static bool ConfigureSurface(example_t *state, uint32_t width, uint32_t height) {
	WGPUSurfaceConfiguration configuration = WGPU_SURFACE_CONFIGURATION_INIT;
	configuration.device = state->device;
	configuration.format = state->color_format;
	configuration.usage = WGPUTextureUsage_RenderAttachment;
	configuration.width = width;
	configuration.height = height;
	configuration.alphaMode = WGPUCompositeAlphaMode_Opaque;
	configuration.presentMode = WGPUPresentMode_Fifo;
	wgpuSurfaceConfigure(state->surface, &configuration);

	ReleaseDepth(state);
	WGPUTextureDescriptor depth_descriptor = WGPU_TEXTURE_DESCRIPTOR_INIT;
	depth_descriptor.usage = WGPUTextureUsage_RenderAttachment;
	depth_descriptor.dimension = WGPUTextureDimension_2D;
	depth_descriptor.size.width = width;
	depth_descriptor.size.height = height;
	depth_descriptor.format = EXAMPLE_DEPTH_FORMAT;
	state->depth_texture = wgpuDeviceCreateTexture(state->device, &depth_descriptor);
	state->depth_view = state->depth_texture ? wgpuTextureCreateView(state->depth_texture, NULL) : NULL;
	if (!state->depth_view || !ResizePostfxTargets(state, width, height)) {
		ReleaseDepth(state);
		return false;
	}
	state->width = width;
	state->height = height;
	state->surface_stale = false;
	return true;
}

static bool UploadPendingAtlases(example_t *state) {
	bool uploaded = true;
	tfx_impl_atlas_t *atlas = example_scene_GetPendingAtlas(&state->scene);
	while (atlas) {
		uploaded = tfx_impl_webgpu_UploadAtlas(&state->renderer, atlas) && uploaded;
		tfx_impl_FreeAtlasPixels(atlas);
		atlas = example_scene_GetPendingAtlas(&state->scene);
	}
	return uploaded;
}

static void UpdateHud(example_t *state, unsigned int frames_per_second) {
	tfx_version_t version = tfx_GetVersion();
	tfx_gpu_particle_stats_t gpu_stats = tfx_GetGPUParticleStats(state->scene.stage);
	char status[384];
	snprintf(status, sizeof(status),
		"TimelineFX WebGPU (%s) - %s %i.%i - %u fps - %u CPU particles - %u GPU particles - %llu dropped - Bloom: %s",
		state->adapter_name[0] ? state->adapter_name : "Browser", version.name, version.major, version.minor, frames_per_second,
		tfx_GetParticleCount(state->scene.stage), gpu_stats.estimated_live_particles, (unsigned long long)gpu_stats.dropped_spawns,
		state->postfx.bloom_enabled ? "ON" : "OFF");
	SetStatusText(status);
}

static void WritePostfxUniformBlock(example_postfx_t *postfx, uint32_t block_index, const example_postfx_uniforms_t *uniforms) {
	memcpy(postfx->uniform_staging + (size_t)block_index * EXAMPLE_POSTFX_UNIFORM_BLOCK_SIZE, uniforms, sizeof(example_postfx_uniforms_t));
}

static void RunFullscreenPass(WGPUCommandEncoder encoder, WGPUTextureView target, WGPULoadOp load_op, WGPURenderPipeline pipeline, WGPUBindGroup bind_group, uint32_t uniform_block) {
	WGPURenderPassColorAttachment attachment = WGPU_RENDER_PASS_COLOR_ATTACHMENT_INIT;
	attachment.view = target;
	attachment.loadOp = load_op;
	attachment.storeOp = WGPUStoreOp_Store;
	WGPURenderPassDescriptor pass_descriptor = WGPU_RENDER_PASS_DESCRIPTOR_INIT;
	pass_descriptor.colorAttachmentCount = 1;
	pass_descriptor.colorAttachments = &attachment;
	WGPURenderPassEncoder pass = wgpuCommandEncoderBeginRenderPass(encoder, &pass_descriptor);
	uint32_t dynamic_offset = uniform_block * EXAMPLE_POSTFX_UNIFORM_BLOCK_SIZE;
	wgpuRenderPassEncoderSetPipeline(pass, pipeline);
	wgpuRenderPassEncoderSetBindGroup(pass, 0, bind_group, 1, &dynamic_offset);
	wgpuRenderPassEncoderDraw(pass, 3, 1, 0, 0);
	wgpuRenderPassEncoderEnd(pass);
	wgpuRenderPassEncoderRelease(pass);
}

static void RenderFrame(example_t *state, WGPUCommandEncoder encoder, WGPUTextureView surface_target, const tfx_impl_uniforms_t *uniforms) {
	example_postfx_t *postfx = &state->postfx;

	//Draw particles and ribbons into the HDR target so heat-boosted 16F color ramps keep values above 1.0 for bloom
	WGPURenderPassColorAttachment color_attachment = WGPU_RENDER_PASS_COLOR_ATTACHMENT_INIT;
	color_attachment.view = postfx->hdr_view;
	color_attachment.loadOp = WGPULoadOp_Clear;
	color_attachment.storeOp = WGPUStoreOp_Store;
	color_attachment.clearValue.r = 0.015;
	color_attachment.clearValue.g = 0.02;
	color_attachment.clearValue.b = 0.035;
	color_attachment.clearValue.a = 1.0;
	WGPURenderPassDepthStencilAttachment depth_attachment = WGPU_RENDER_PASS_DEPTH_STENCIL_ATTACHMENT_INIT;
	depth_attachment.view = state->depth_view;
	depth_attachment.depthLoadOp = WGPULoadOp_Clear;
	depth_attachment.depthStoreOp = WGPUStoreOp_Discard;
	depth_attachment.depthClearValue = 1.f;
	WGPURenderPassDescriptor pass_descriptor = WGPU_RENDER_PASS_DESCRIPTOR_INIT;
	pass_descriptor.colorAttachmentCount = 1;
	pass_descriptor.colorAttachments = &color_attachment;
	pass_descriptor.depthStencilAttachment = &depth_attachment;
	WGPURenderPassEncoder render_pass = wgpuCommandEncoderBeginRenderPass(encoder, &pass_descriptor);
	tfx_impl_webgpu_Render(&state->renderer, render_pass, uniforms);
	wgpuRenderPassEncoderEnd(render_pass);
	wgpuRenderPassEncoderRelease(render_pass);

	uint32_t block = 0;
	if (postfx->bloom_enabled && postfx->mip_count > 0) {
		for (uint32_t mip = 0; mip != postfx->mip_count; ++mip) {
			uint32_t source_width = mip == 0 ? state->width : postfx->mip_widths[mip - 1];
			uint32_t source_height = mip == 0 ? state->height : postfx->mip_heights[mip - 1];
			example_postfx_uniforms_t block_data = {};
			block_data.texel_size[0] = 1.f / (float)source_width;
			block_data.texel_size[1] = 1.f / (float)source_height;
			block_data.threshold = mip == 0 ? postfx->bloom_threshold : 0.f;
			block_data.knee = postfx->bloom_knee;
			WritePostfxUniformBlock(postfx, block, &block_data);
			RunFullscreenPass(encoder, postfx->bloom_mip_views[mip], WGPULoadOp_Clear, postfx->downsample_pipeline, postfx->downsample_bind_groups[mip], block);
			block++;
		}
		for (uint32_t mip = postfx->mip_count - 1; mip != 0; --mip) {
			uint32_t destination_mip = mip - 1;
			example_postfx_uniforms_t block_data = {};
			block_data.texel_size[0] = 1.f / (float)postfx->mip_widths[destination_mip];
			block_data.texel_size[1] = 1.f / (float)postfx->mip_heights[destination_mip];
			WritePostfxUniformBlock(postfx, block, &block_data);
			RunFullscreenPass(encoder, postfx->bloom_mip_views[destination_mip], WGPULoadOp_Load, postfx->upsample_pipeline, postfx->upsample_bind_groups[destination_mip], block);
			block++;
		}
	}

	example_postfx_uniforms_t composite_data = {};
	composite_data.texel_size[0] = 1.f / (float)state->width;
	composite_data.texel_size[1] = 1.f / (float)state->height;
	composite_data.bloom_strength = postfx->bloom_strength;
	composite_data.exposure = postfx->exposure;
	composite_data.white_point = postfx->white_point;
	composite_data.tonemap_enabled = postfx->bloom_enabled ? 1u : 0u;
	WritePostfxUniformBlock(postfx, block, &composite_data);
	RunFullscreenPass(encoder, surface_target, WGPULoadOp_Clear, postfx->composite_pipeline, postfx->composite_bind_group, block);
	block++;

	//Queue writes land ahead of the command buffer submitted right after RenderFrame
	wgpuQueueWriteBuffer(state->queue, postfx->uniforms, 0, postfx->uniform_staging, (size_t)block * EXAMPLE_POSTFX_UNIFORM_BLOCK_SIZE);
}

static void QueryCanvasSize(uint32_t *out_width, uint32_t *out_height) {
	double css_width = 0.0;
	double css_height = 0.0;
	emscripten_get_element_css_size("#canvas", &css_width, &css_height);
	double device_pixel_ratio = emscripten_get_device_pixel_ratio();
	if (device_pixel_ratio > 2.0) {
		device_pixel_ratio = 2.0;
	}
	if (device_pixel_ratio < 1.0) {
		device_pixel_ratio = 1.0;
	}
	*out_width = css_width > 0.0 ? (uint32_t)floor(css_width * device_pixel_ratio + 0.5) : 0u;
	*out_height = css_height > 0.0 ? (uint32_t)floor(css_height * device_pixel_ratio + 0.5) : 0u;
}

static void MainLoop(void *userdata) {
	example_t *state = (example_t *)userdata;
	if (state->device_lost) {
		return;
	}
	uint32_t width = 0;
	uint32_t height = 0;
	QueryCanvasSize(&width, &height);
	if (width == 0 || height == 0) {
		return;
	}
	if (state->surface_stale || width != state->width || height != state->height) {
		if (!ConfigureSurface(state, width, height)) {
			return;
		}
	}

	double now = emscripten_get_now();
	double elapsed_milliseconds = now - state->last_time;
	state->last_time = now;
	if (elapsed_milliseconds < 0.0) {
		elapsed_milliseconds = 0.0;
	}
	if (elapsed_milliseconds > EXAMPLE_MAX_FRAME_MILLISECONDS) {
		elapsed_milliseconds = EXAMPLE_MAX_FRAME_MILLISECONDS;
	}

	tfx_impl_frame_t frame;
	tfx_impl_uniforms_t uniforms;
	example_scene_Update(&state->scene, elapsed_milliseconds, (float)state->width, (float)state->height, tfx_impl_clip_space_depth_zero_to_one, &frame, &uniforms);
	UploadPendingAtlases(state);
	tfx_impl_webgpu_UploadFrame(&state->renderer, &frame);

	//Compute always runs because every GPU particle fetch has to be dispatched
	WGPUCommandEncoder encoder = wgpuDeviceCreateCommandEncoder(state->device, NULL);
	tfx_impl_webgpu_Compute(&state->renderer, encoder, &uniforms);
	WGPUSurfaceTexture surface_texture = WGPU_SURFACE_TEXTURE_INIT;
	wgpuSurfaceGetCurrentTexture(state->surface, &surface_texture);
	bool acquired = surface_texture.status == WGPUSurfaceGetCurrentTextureStatus_SuccessOptimal || surface_texture.status == WGPUSurfaceGetCurrentTextureStatus_SuccessSuboptimal;
	WGPUTextureView target = acquired && surface_texture.texture ? wgpuTextureCreateView(surface_texture.texture, NULL) : NULL;
	if (target) {
		RenderFrame(state, encoder, target, &uniforms);
	}
	state->surface_stale = surface_texture.status != WGPUSurfaceGetCurrentTextureStatus_SuccessOptimal;
	WGPUCommandBuffer commands = wgpuCommandEncoderFinish(encoder, NULL);
	wgpuQueueSubmit(state->queue, 1, &commands);
	wgpuCommandBufferRelease(commands);
	wgpuCommandEncoderRelease(encoder);
	if (target) {
		wgpuTextureViewRelease(target);
	}
	if (surface_texture.texture) {
		wgpuTextureRelease(surface_texture.texture);
	}

	state->frame_count++;
	state->title_timer += elapsed_milliseconds;
	if (state->title_timer >= 1000.0) {
		state->last_fps = state->frame_count;
		UpdateHud(state, state->last_fps);
		state->title_timer -= 1000.0;
		state->frame_count = 0;
	}
}

static void StartDemo(example_t *state) {
	WGPUSurfaceCapabilities capabilities = WGPU_SURFACE_CAPABILITIES_INIT;
	wgpuSurfaceGetCapabilities(state->surface, state->adapter, &capabilities);
	state->color_format = capabilities.formatCount > 0 ? capabilities.formats[0] : WGPUTextureFormat_BGRA8Unorm;
	for (size_t index = 0; index != capabilities.formatCount; ++index) {
		if (capabilities.formats[index] == WGPUTextureFormat_BGRA8Unorm || capabilities.formats[index] == WGPUTextureFormat_RGBA8Unorm) {
			state->color_format = capabilities.formats[index];
			break;
		}
	}
	wgpuSurfaceCapabilitiesFreeMembers(capabilities);

	uint32_t width = 0;
	uint32_t height = 0;
	QueryCanvasSize(&width, &height);
	if (width == 0 || height == 0) {
		width = 1280;
		height = 800;
	}

	//Single-threaded WASM SIMD128: pass 1 thread so no worker threads or SharedArrayBuffer are needed
	tfx_BeginTimelineFX(1, EXAMPLE_MEMORY_POOL_SIZE);
	bool ready = InitPostfxPipelines(state)
		&& ConfigureSurface(state, width, height)
		&& tfx_impl_webgpu_Init(&state->renderer, state->device, EXAMPLE_HDR_FORMAT, EXAMPLE_DEPTH_FORMAT, TFX_EXAMPLE_SHADER_FOLDER)
		&& example_scene_Load(&state->scene, EXAMPLE_LIBRARY_PATH, EXAMPLE_SECOND_LIBRARY_PATH, EXAMPLE_SPRITE_DATA_PATH, EXAMPLE_FEATURES)
		&& tfx_impl_webgpu_CreateAtlas(&state->renderer, state->scene.atlas_layer_size, state->scene.atlas_layer_count)
		&& UploadPendingAtlases(state)
		&& (!state->scene.animation_manager || tfx_impl_webgpu_UploadSpriteData(&state->renderer, state->scene.animation_manager, state->scene.baked_shapes));
	if (!ready) {
		example_scene_Shutdown(&state->scene);
		tfx_EndTimelineFX();
		tfx_impl_webgpu_Shutdown(&state->renderer);
		ReleasePostfx(&state->postfx);
		ReleaseDepth(state);
		ShowFallbackMessage("Could not initialise the TimelineFX WebGPU pipelines or scene. Check the browser console for details.");
		return;
	}

	if (state->test_debug_output) {
		WGPUBufferDescriptor invalid = WGPU_BUFFER_DESCRIPTOR_INIT;
		invalid.usage = WGPUBufferUsage_MapRead | WGPUBufferUsage_Storage;
		invalid.size = 16;
		WGPUBuffer buffer = wgpuDeviceCreateBuffer(state->device, &invalid);
		if (buffer) {
			wgpuBufferRelease(buffer);
		}
	}
	if (state->updates_per_second > 0.0) {
		tfx_SetGPUSizingUpdateRate((float)state->updates_per_second);
	}
	example_scene_Start(&state->scene);
	if (state->updates_per_second > 0.0) {
		state->scene.timer = tfx_impl_CreateTimer(state->updates_per_second);
	}

	emscripten_set_keydown_callback(EMSCRIPTEN_EVENT_TARGET_WINDOW, state, EM_TRUE, KeyDownCallback);
	emscripten_set_wheel_callback("#canvas", state, EM_TRUE, WheelCallback);
	state->last_time = emscripten_get_now();
	UpdateHud(state, 0);
	printf("Space: burst  O: pause the camera  L: free and reload the second library  B: toggle bloom/tonemap  Mouse wheel: zoom\n");
	if (!state->device_lost) {
		state->main_loop_running = true;
		emscripten_set_main_loop_arg(MainLoop, state, 0, false);
	}
}

static void RequestDeviceCallback(WGPURequestDeviceStatus status, WGPUDevice device, WGPUStringView message, void *userdata1, void *userdata2) {
	(void)userdata2;
	example_t *state = (example_t *)userdata1;
	if (status != WGPURequestDeviceStatus_Success || !device) {
		char buffer[512];
		snprintf(buffer, sizeof(buffer), "Could not create the WebGPU device: %.*s", (int)message.length, message.data ? message.data : "");
		ShowFallbackMessage(buffer);
		return;
	}
	state->device = device;
	state->queue = wgpuDeviceGetQueue(device);
	StartDemo(state);
}

static void RequestAdapterCallback(WGPURequestAdapterStatus status, WGPUAdapter adapter, WGPUStringView message, void *userdata1, void *userdata2) {
	(void)userdata2;
	example_t *state = (example_t *)userdata1;
	if (status != WGPURequestAdapterStatus_Success || !adapter) {
		char buffer[512];
		snprintf(buffer, sizeof(buffer), "WebGPU is unavailable in this browser or no compatible GPU adapter was found: %.*s",
			(int)message.length, message.data ? message.data : "");
		ShowFallbackMessage(buffer);
		return;
	}
	state->adapter = adapter;
	WGPUAdapterInfo info = WGPU_ADAPTER_INFO_INIT;
	wgpuAdapterGetInfo(adapter, &info);
	if (info.description.length > 0 && info.description.data) {
		snprintf(state->adapter_name, sizeof(state->adapter_name), "%.*s", (int)info.description.length, info.description.data);
	} else if (info.device.length > 0 && info.device.data) {
		snprintf(state->adapter_name, sizeof(state->adapter_name), "%.*s", (int)info.device.length, info.device.data);
	} else {
		snprintf(state->adapter_name, sizeof(state->adapter_name), "Browser WebGPU");
	}
	printf("WebGPU adapter: %s\n", state->adapter_name);
	wgpuAdapterInfoFreeMembers(info);

	//Default WebGPU limits (128 MB storage binding, 8 storage buffers per stage) are enough for this scene and stay mobile-safe
	WGPUDeviceDescriptor device_descriptor = WGPU_DEVICE_DESCRIPTOR_INIT;
	device_descriptor.label = ExampleString("TimelineFX Emscripten WebGPU example");
	device_descriptor.uncapturedErrorCallbackInfo.callback = UncapturedErrorCallback;
	device_descriptor.deviceLostCallbackInfo.mode = WGPUCallbackMode_AllowSpontaneous;
	device_descriptor.deviceLostCallbackInfo.callback = DeviceLostCallback;
	device_descriptor.deviceLostCallbackInfo.userdata1 = state;
	WGPURequestDeviceCallbackInfo device_callback = WGPU_REQUEST_DEVICE_CALLBACK_INFO_INIT;
	device_callback.mode = WGPUCallbackMode_AllowSpontaneous;
	device_callback.callback = RequestDeviceCallback;
	device_callback.userdata1 = state;
	wgpuAdapterRequestDevice(adapter, &device_descriptor, device_callback);
}

int main(void) {
	memset(&example, 0, sizeof(example));
	example.test_debug_output = QueryFlagEnabled("test-debug-output");
	example.updates_per_second = QueryDoubleParam("rate");

	example.instance = wgpuCreateInstance(NULL);
	if (!example.instance) {
		ShowFallbackMessage("Could not create a WebGPU instance. This browser may not support WebGPU.");
		return 1;
	}
	WGPUEmscriptenSurfaceSourceCanvasHTMLSelector surface_source = WGPU_EMSCRIPTEN_SURFACE_SOURCE_CANVAS_HTML_SELECTOR_INIT;
	surface_source.selector = ExampleString("#canvas");
	WGPUSurfaceDescriptor surface_descriptor = WGPU_SURFACE_DESCRIPTOR_INIT;
	surface_descriptor.nextInChain = &surface_source.chain;
	example.surface = wgpuInstanceCreateSurface(example.instance, &surface_descriptor);
	if (!example.surface) {
		ShowFallbackMessage("Could not create a WebGPU surface for #canvas.");
		return 1;
	}

	SetStatusText("Requesting WebGPU adapter and compiling shaders...");
	WGPURequestAdapterOptions adapter_options = WGPU_REQUEST_ADAPTER_OPTIONS_INIT;
	adapter_options.powerPreference = WGPUPowerPreference_HighPerformance;
	adapter_options.compatibleSurface = example.surface;
	WGPURequestAdapterCallbackInfo adapter_callback = WGPU_REQUEST_ADAPTER_CALLBACK_INFO_INIT;
	adapter_callback.mode = WGPUCallbackMode_AllowSpontaneous;
	adapter_callback.callback = RequestAdapterCallback;
	adapter_callback.userdata1 = &example;
	wgpuInstanceRequestAdapter(example.instance, &adapter_options, adapter_callback);
	return 0;
}
