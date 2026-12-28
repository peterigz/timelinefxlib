/*
	TimelineFX shaders

	The library's reference shaders, one file a host can copy into its renderer and compile with Slang, one entry point at a time: the
	compute kernel for Run on GPU emitters, which compiles for Vulkan, D3D12, D3D11, Metal, OpenGL or WebGPU, and the billboard, ribbon,
	baked playback and bounds passes. Every render pass compiles for the bindless model, and all but the bounds for the fixed bindings.
	Each entry point has a section of its own, and whatever more than one of them uses is in the shared code at the top.
	Search for a keyword below to jump to its section (in Vim, * on the keyword):

	[Shared_Code]                               Everything more than one entry point uses, and every resource declaration
		[Shared_hashes]                         Two pi, the seed hash and its unit draws
		[Shared_math]                           Packing constants, quaternions, half floats, vertex formats, the billboard rotation and octahedral normals
		[Graph_lookups]                         Graph sampling, the twin of tfx__sample_wide_graph
		[Value_noise]                           tfx__wide_value_noise_3d, for the kernel's noise force and the ribbon noise
		[Render_rows]                           The instance, render row and push constant structs, byte for byte mirrors of their C structs
		[Binding_macros]                        TFX_FIXED_BINDINGS, the per target cases and the fixed binding classes
		[Resource_bindings]                     Every buffer, image and push constant block, the kernel's first so Metal's buffer slots hold
			[Fixed_render_bindings]             Each render entry point's slots under TFX_FIXED_BINDINGS
		[Render_access]                         The accessors every render pass read and write goes through
		[Billboard_draw]                        Billboard varyings, and the live and baked billboard draws the vertex shaders build on
		[Ribbon_shape]                          Ribbon graph slots, gradient noise and path sampling, for the ribbon build and bounds
		[Ribbon_draw]                           Ribbon varyings and tfx_ribbon_draw
		[Particle_shading]                      Billboard and ribbon shading, and the lighting for layers with tfxLayerFlags_lit
		[Playback_helpers]                      The baked playback passes' instance search and frame lerp

	[Compute_Shaders]
		[GPU_Simulation]                        simulate_particles, the kernel for Run on GPU emitters
			[Buffer_rows]                       The kernel's row structs, byte for byte mirrors of the C structs in timelinefx.h
			[Noise_fields]                      White, simplex and curl noise, ports of the CPU's wide noise
			[Spawn_generation]                  One particle from a tick's spawn block, the twin of tfx__generate_gpu_spawn
				[Spawn_constants]               Block flags, hash axes, emission types
				[Spawn_rows]                    The block's five rows, runs, multipliers and the generated spawn
				[Spawn_math]                    Packing, Euler spins, the fast inverse square root and cone draws
				[Grid_and_sequences]            Uniform distribution sequences and grid marching
				[Stepped_angles]                Stepped emission and roll divisions
				[Spawn_shapes]                  Area, line, ellipse, disc and cylinder positions and directions
				[Generate_spawn]                The whole particle
			[Buffer_access]                     The kernel's tfx_load_* and tfx_store_* functions, for each binding model
			[Kernel_constants]                  Graph slots, dispatch, particle, tick and force flags
			[Instance_packing]                  Pack helpers and the spin quaternion
			[Emitter_forces]                    Wind, attract, vortex, shockwave and noise from one force row
			[Ring_space]                        Ring space to world, the particle context and the location frame
			[Force_rows]                        Location timed forces and tfx_force_medium over the tick's rows
			[Host_hooks]                        ITfxParticleUpdate, ITfxParticleSpawn and ITfxParticleWrite
			[Particle_control]                  Velocity, forces, weight, drag, integration and age
			[Instance_write]                    Spin, image frame and the instance write
			[Spawn_ingest]                      A tick's spawns, generated from its block or loaded from rows
			[Kernel_body]                       tfx_simulate and its overloads
			[Entry_point]                       Picking the push constants per target, and simulate_particles
		[Ribbon_Generation]                     tfx_ribbon_compute and tfx_trail_compute, a bucket's ribbon and trail vertexes and indexes
		[Billboard_Baked_Playback]              tfx_sprite_playback, a baked frame's sprites into billboard instances
		[Ribbon_Baked_Playback]                 tfx_ribbon_playback, a baked frame's ribbons into the ribbons tfx_ribbon_compute builds
		[Baked_Bounding_boxes]                  tfx_sprite_bounds and tfx_ribbon_bounds, a baked frame's bounding box

	[Vertex_Shaders]
		[Billboard_Vertex]                      tfx_billboard_vertex, the live billboard draw
		[Billboard_Lit_Vertex]                  tfx_billboard_lit_vertex, the live billboard draw for a lit layer
		[Billboard_Baked_Vertex]                tfx_billboard_baked_vertex, the baked billboard draw
		[Billboard_Baked_Lit_Vertex]            tfx_billboard_baked_lit_vertex, the baked billboard draw for a lit layer
		[Ribbon_Vertex]                         tfx_ribbon_vertex, for live and baked ribbons
		[Ribbon_Lit_Vertex]                     tfx_ribbon_lit_vertex, for live and baked ribbons on a lit layer

	[Fragment_Shaders]
		[Billboard_Fragment]                    tfx_billboard_fragment, for live and baked billboards
		[Billboard_Cutout_Fragment]             tfx_billboard_cutout_fragment, for layers that write depth
		[Billboard_Lit_Fragment]                tfx_billboard_lit_fragment
		[Billboard_Lit_Cutout_Fragment]         tfx_billboard_lit_cutout_fragment
		[Ribbon_Fragment]                       tfx_ribbon_fragment
		[Ribbon_Cutout_Fragment]                tfx_ribbon_cutout_fragment, for layers that write depth
		[Ribbon_Lit_Fragment]                   tfx_ribbon_lit_fragment
		[Ribbon_Lit_Cutout_Fragment]            tfx_ribbon_lit_cutout_fragment
*/

//==================================================================================================================================
//        Shared_Code
//==================================================================================================================================

//--- Shared_hashes

//The constants and hashes the rest of the file shares, each the twin of the CPU function it names

//tfxPI2
static const float tfx_two_pi = 6.283185307;

//tfx__seedgen_u32, a murmur3 finalizer. tfx__wide_seedgen_base(base, h) is tfx_seedgen(base ^ h)
uint tfx_seedgen(uint hash) {
	hash ^= hash >> 15;
	hash *= 0x85ebca6bu;
	hash ^= hash >> 13;
	hash *= 0xc2b2ae35u;
	hash ^= hash >> 16;
	return hash;
}

//tfx__white_unit and tfx__wide_white_unit: the signed reinterpret is what centres it on 0
float tfx_white_unit(uint seed, uint axis) {
	return (float(int(tfx_seedgen(seed ^ axis))) / 4294967295.0) * 2.0;
}

//tfx__hash_unit, exact on both sides because 24 bits convert to a float without rounding
float tfx_hash_unit(uint seed, uint axis) {
	return float(tfx_seedgen(seed ^ axis) >> 8) * (1.0 / 16777216.0);
}

//--- Shared_math

static const uint tfx_invalid_index = 0xFFFFFFFFu;
static const uint tfx_quad_indexes[6] = { 0, 1, 2, 2, 1, 3 };
//The epsilon keeps cross(up, alignment) from reaching zero for an alignment straight up or down, which is why the alignment frame needs no fallback
static const float3 tfx_billboard_up = float3(0, 1, 0.00001);
static const float tfx_size_packed_scale = 32767.0 / 64.0;
static const float tfx_color_packed_scale = 32767.0 / 128.0;
static const float tfx_size_unpack_scale = 64.0 / 32767.0;
static const float tfx_color_unpack_scale = 128.0 / 32767.0;
static const uint tfx_capture_bit = 1 << 15;
static const uint tfx_prealigned_vector_flag = 1u << 2;

//tfx__wide_unpack16bit: each lane sign extended, x and y from .x, z and w from .y
float4 tfx_unpack16bit_quaternion(uint2 packed) {
	const int4 values = int4(int(packed.x << 16) >> 16, int(packed.x) >> 16, int(packed.y << 16) >> 16, int(packed.y) >> 16);
	return float4(values) * (1.0 / 32767.0);
}

//f16tof32 and f32tof16 lower to 16 bit types on SPIR-V, which need shaderInt16 and shaderFloat16. The GLSL.std.450 pair needs neither
float tfx_half_to_float(uint value) {
	__target_switch {
	case spirv:
		return spirv_asm {
			%unpacked:$$float2 = OpExtInst glsl450 UnpackHalf2x16 $value;
			result:$$float = OpCompositeExtract %unpacked 0
		};
	default:
		return f16tof32(value);
	}
}

//The half in the low 16 bits, the high 16 bits zero
uint tfx_float_to_half(float value) {
	__target_switch {
	case spirv:
		float2 packing = float2(value, 0.0);
		return spirv_asm {
			result:$$uint = OpExtInst glsl450 PackHalf2x16 $packing
		};
	default:
		return f32tof16(value);
	}
}

//The CPU's rotate by quaternion, tfx__wide_transform_quaternion_vec3
float3 tfx_rotate_vector(float3 v, float4 q) {
	return v + 2.0 * cross(cross(v, q.xyz) + q.w * v, q.xyz);
}

//tfx_quaternion_t's operator*, xyzw
float4 tfx_multiply_quaternions(float4 a, float4 b) {
	return float4(
		a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
		a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
		a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
		a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z);
}

//The r16g16_sscaled vertex format: two sign extended 16 bit halves
float2 tfx_unpack_sscaled16x2(uint packed) {
	return float2(float(int(packed << 16) >> 16), float(int(packed) >> 16));
}

//The r16g16_sint vertex format
int2 tfx_unpack_sint16x2(uint packed) {
	return int2(int(packed << 16) >> 16, int(packed) >> 16);
}

//Two unsigned 16 bit halves
float2 tfx_unpack_uscaled16x2(uint packed) {
	return float2(float(packed & 0xFFFFu), float(packed >> 16));
}

//GLSL's unpackSnorm4x8, xyz of it
float3 tfx_unpack_snorm8x3(uint packed) {
	const int3 value = int3(int(packed << 24) >> 24, int(packed << 16) >> 24, int(packed << 8) >> 24);
	return max(float3(value) / 127.0, -1.0);
}

//GLSL's unpackSnorm4x8
float4 tfx_unpack_snorm8x4(uint packed) {
	const int4 value = int4(int(packed << 24) >> 24, int(packed << 16) >> 24, int(packed << 8) >> 24, int(packed) >> 24);
	return max(float4(value) / 127.0, -1.0);
}

//GLSL's unpackUnorm4x8
float4 tfx_unpack_unorm8x4(uint packed) {
	return float4(float(packed & 0xFFu), float((packed >> 8) & 0xFFu), float((packed >> 16) & 0xFFu), float(packed >> 24)) / 255.0;
}

//GLSL's packUnorm4x8
uint tfx_pack_unorm8x4(float4 value) {
	const uint4 scaled = uint4(round(saturate(value) * 255.0));
	return scaled.x | (scaled.y << 8) | (scaled.z << 16) | (scaled.w << 24);
}

//GLSL's packSnorm4x8
uint tfx_pack_snorm8x4(float4 value) {
	const int4 scaled = int4(round(clamp(value, -1.0, 1.0) * 127.0));
	return (uint(scaled.x) & 0xFFu) | ((uint(scaled.y) & 0xFFu) << 8) | ((uint(scaled.z) & 0xFFu) << 16) | ((uint(scaled.w) & 0xFFu) << 24);
}

//GLSL's packSnorm2x16
uint tfx_pack_snorm16x2(float2 value) {
	const int2 scaled = int2(round(clamp(value, -1.0, 1.0) * 32767.0));
	return (uint(scaled.x) & 0xFFFFu) | (uint(scaled.y) << 16);
}

//GLSL's mat3(a, b, c) takes columns, Slang's float3x3(a, b, c) takes rows. Built element by element, because Metal's vertex stage has no transpose
float3x3 tfx_matrix_from_columns(float3 first, float3 second, float3 third) {
	return float3x3(first.x, second.x, third.x,
	                first.y, second.y, third.y,
	                first.z, second.z, third.z);
}

float3x3 tfx_view_rotation(float4x4 view) {
	return float3x3(view[0].xyz, view[1].xyz, view[2].xyz);
}

float3x3 tfx_quaternion_to_matrix(float4 q) {
	const float xx = q.x * q.x; const float xy = q.x * q.y; const float xz = q.x * q.z; const float xw = q.x * q.w;
	const float yy = q.y * q.y; const float yz = q.y * q.z; const float yw = q.y * q.w;
	const float zz = q.z * q.z; const float zw = q.z * q.w;
	return float3x3(
		1.0 - 2.0 * (yy + zz), 2.0 * (xy - zw), 2.0 * (xz + yw),
		2.0 * (xy + zw), 1.0 - 2.0 * (xx + zz), 2.0 * (yz - xw),
		2.0 * (xz - yw), 2.0 * (yz + xw), 1.0 - 2.0 * (xx + yy));
}

//The world frame of a quad aligned to the vector: tangent, bitangent and the alignment as its columns
float3x3 tfx_alignment_frame(float3 alignment) {
	const float3 normal = normalize(alignment);
	const float3 tangent = normalize(cross(tfx_billboard_up, normal));
	const float3 bitangent = normalize(cross(normal, tangent));
	return tfx_matrix_from_columns(tangent, bitangent, normal);
}

//The quad's rotation for its alignment mode, from the lowest 2 bits of the emitter properties flags:
//00 faces the camera, 01 doesn't, 10 faces the camera and rolls to the alignment, 11 aligns to the vector with no camera facing
float3x3 tfx_billboard_rotation(float4 quaternion, float3 alignment, float3 camera_relative_alignment, uint align_flags) {
	const float3x3 spin = tfx_quaternion_to_matrix(quaternion);
	const float3x3 align_matrix = tfx_alignment_frame(alignment);
	//The roll that turns the view's up, (0, 1), to the alignment projected onto the view plane
	const float2 align_xy = normalize(camera_relative_alignment.xy + 0.00001);
	const float roll_cos = align_xy.y;
	const float roll_sin = -align_xy.x;
	const float3x3 roll_matrix = tfx_matrix_from_columns(float3(roll_cos, roll_sin, 0.0), float3(-roll_sin, roll_cos, 0.0), float3(0.0, 0.0, 1.0));
	if (align_flags == 0x3u) {
		return mul(align_matrix, spin);
	} else if (align_flags == 0x2u) {
		return mul(roll_matrix, spin);
	}
	return spin;
}

//A quad corner before rotation, corners 0 to 3 being top left, top right, bottom left, bottom right
float3 tfx_billboard_corner(uint corner, float2 size, float2 handle) {
	const float2 corner_position = float2(float(corner & 1u), float(corner >> 1));
	return float3(size.x * (corner_position.x - handle.x), -size.y * (corner_position.y - handle.y), 0);
}

//A unit normal folded onto the octahedron as two snorm16s, x in the low half
uint tfx_pack_octahedral_normal(float3 normal) {
	normal /= abs(normal.x) + abs(normal.y) + abs(normal.z);
	float2 folded = normal.xy;
	if (normal.z < 0.0) {
		folded = (1.0 - abs(normal.yx)) * float2(normal.x >= 0.0 ? 1.0 : -1.0, normal.y >= 0.0 ? 1.0 : -1.0);
	}
	const int2 quantised = int2(round(clamp(folded, -1.0, 1.0) * 32767.0));
	return (uint(quantised.x) & 0xFFFFu) | (uint(quantised.y) << 16);
}

float3 tfx_unpack_octahedral_normal(uint packed) {
	const float2 folded = float2(float(int(packed << 16) >> 16), float(int(packed) >> 16)) * (1.0 / 32767.0);
	float3 normal = float3(folded, 1.0 - abs(folded.x) - abs(folded.y));
	const float under = saturate(-normal.z);
	normal.xy += float2(normal.x >= 0.0 ? -under : under, normal.y >= 0.0 ? -under : under);
	return normalize(normal);
}

float3 tfx_safe_normalize(float3 v) {
	return v * rsqrt(dot(v, v) + 1e-16);
}

//--- Graph_lookups

//Graph lookups for the GPU kernels. Mirrors tfx__sample_wide_graph: one segment, easing, then bezier or linear, then the oscillator

static const int tfx_graph_use_bezier_sampling = 1;
static const int tfx_graph_enable_oscillator = 2;

static const int tfx_easing_constant = 0;
static const int tfx_easing_in = 4;
static const int tfx_easing_out = 5;
static const int tfx_easing_in_out = 6;
static const int tfx_easing_linear = 16;
static const int tfx_easing_smoothstep = 17;
static const int tfx_easing_out_in = 18;

//Mirrors tfx_gpu_graph_data_t, one per graph from tfx_GetGPUGraphLookupsBuffer
struct tfx_gpu_graph_data {
	float4 node_data;					//from, curve1, curve2, to
	float4 oscillator;					//frequency, amplitude, offset_x, offset_y
	int easing_type;
	int flags;
	int padding[2];
};

float tfx_apply_easing(int easing_type, float t) {
	switch (easing_type) {
		case tfx_easing_constant: return 0.0;
		case tfx_easing_in: return t * t * t;
		case tfx_easing_out: {
			float inverse = 1.0 - t;
			return 1.0 - inverse * inverse * inverse;
		}
		case tfx_easing_in_out: {
			float t3 = -2.0 * t + 2.0;
			t3 = t3 * t3 * t3;
			return t <= 0.5 ? 4.0 * t * t * t : 1.0 - t3 * 0.5;
		}
		case tfx_easing_smoothstep: return t * t * (3.0 - 2.0 * t);
		case tfx_easing_out_in: return t <= 0.5 ? t * (2.0 - 2.0 * t) : 2.0 * (t - 0.5) * (t - 0.5) + 0.5;
		default: return t;
	}
}

//Constant easing samples t = 0, so the CPU skips the bezier and the oscillator for it, and so does this
float tfx_sample_graph(tfx_gpu_graph_data graph, float t) {
	if (graph.easing_type == tfx_easing_constant) {
		return graph.node_data.x;
	}
	const float time = graph.easing_type == tfx_easing_linear ? t : tfx_apply_easing(graph.easing_type, t);
	float value;
	if ((graph.flags & tfx_graph_use_bezier_sampling) != 0) {
		const float inverse = 1.0 - time;
		const float weight1 = inverse * inverse * inverse;
		const float weight2 = 3.0 * inverse * inverse * time;
		const float weight3 = 3.0 * inverse * time * time;
		const float weight4 = time * time * time;
		value = weight1 * graph.node_data.x + weight2 * graph.node_data.y + weight3 * graph.node_data.z + weight4 * graph.node_data.w;
	} else {
		value = graph.node_data.x + (graph.node_data.w - graph.node_data.x) * time;
	}
	if ((graph.flags & tfx_graph_enable_oscillator) != 0 && graph.oscillator.x != 0.0 && graph.oscillator.y != 0.0) {
		const float oscillator = 0.5 + sin((time + graph.oscillator.z) * graph.oscillator.x * tfx_two_pi) * graph.oscillator.y;
		value *= oscillator + graph.oscillator.w;
	}
	return value;
}

//--- Value_noise

//tfx__wide_value_noise_3d, which the kernel's noise force and the ribbon noise both sample
float3 tfx_value_noise_corner(uint lattice_x, uint lattice_y, uint lattice_z) {
	const uint h = tfx_seedgen((lattice_x + lattice_y) ^ lattice_z);
	return float3(float((h >> 20) & 0x3FFu), float((h >> 10) & 0x3FFu), float(h & 0x3FFu)) * (1.0 / 511.0) - 1.0;
}

float3 tfx_value_noise_lerp(float3 a, float3 b, float t) {
	return t * (b - a) + a;
}

float3 tfx_value_noise_3d(float3 position) {
	const float3 floor_position = floor(position);
	float3 fade = position - floor_position;
	fade = fade * fade * (3.0 - 2.0 * fade);

	const uint3 primes = uint3(1619u, 31337u, 6971u);
	const uint3 lattice0 = uint3(int3(floor_position)) * primes;
	const uint3 lattice1 = lattice0 + primes;

	float3 edge = tfx_value_noise_lerp(tfx_value_noise_corner(lattice0.x, lattice0.y, lattice0.z), tfx_value_noise_corner(lattice1.x, lattice0.y, lattice0.z), fade.x);
	const float3 slice = tfx_value_noise_lerp(edge, tfx_value_noise_lerp(tfx_value_noise_corner(lattice0.x, lattice1.y, lattice0.z), tfx_value_noise_corner(lattice1.x, lattice1.y, lattice0.z), fade.x), fade.y);
	edge = tfx_value_noise_lerp(tfx_value_noise_corner(lattice0.x, lattice0.y, lattice1.z), tfx_value_noise_corner(lattice1.x, lattice0.y, lattice1.z), fade.x);
	return tfx_value_noise_lerp(slice, tfx_value_noise_lerp(edge, tfx_value_noise_lerp(tfx_value_noise_corner(lattice0.x, lattice1.y, lattice1.z), tfx_value_noise_corner(lattice1.x, lattice1.y, lattice1.z), fade.x), fade.y), fade.z);
}

//--- Render_rows

//The rows the draw, ribbon and baked playback passes read and the instance the kernel writes, each the byte for byte mirror of its C struct, padded where C pads

//Mirrors tfx_instance_t
struct tfx_instance {
	float4 position;					//Stretch in w
	uint2 quaternion;					//16 bit snorm: .x = X|Y, .y = Z|W
	uint size;
	uint alignment;
	uint intensity_gradient_map;
	uint curved_alpha_life;
	uint indexes;						//[gpu property index << 16, capture flag << 15, image frame in the low 13 bits]
	uint captured_index;				//Low 28 bits, only read when the capture flag is set
};

//Mirrors tfx_gpu_image_data_t
struct tfx_image_data {
	float4 uv;
	uint2 uv_packed;
	float2 image_size;
	uint texture_array_index;			//[bindless image index << 16 | animation frame]
	float animation_frames;
	float padding[2];
};

//Mirrors tfx_gpu_particle_properties_t
struct tfx_emitter_properties {
	float2 image_handle;
	uint color_ramp_indexes;			//[color ramp layer << 8 | color ramp row]
	uint flags;							//Bits 0..1: billboard alignment, bit 2: prealigned vector, bit 3: reverse animation (baked), bits 8..15: camera fade near unorm8, bits 16..31: camera fade distance fp16
	uint start_frame_index;
	float animation_frames;
	float alpha_threshold;
	uint lighting;						//[wrap unorm8 << 16 | roundness unorm8 << 8], for the lit entry points
};

//Mirrors tfx_uniform_buffer_data_t. column_major because the Slang API's sessions default to row major, where slangc defaults to column major
struct tfx_view_uniforms {
	column_major float4x4 view;
	column_major float4x4 projection;
	float2 screen_size;
	uint milliseconds;
	float timer_lerp;
	float update_time;
};

//tfx_view_uniforms followed by the tfx_view_light_t at tfxVIEW_LIGHT_OFFSET, which only the lit fragments read. The pads are scalars because
//std140 and WGSL align a float3 to 16 where D3D doesn't
struct tfx_lit_view_uniforms {
	column_major float4x4 view;
	column_major float4x4 projection;
	float2 screen_size;
	uint milliseconds;
	float timer_lerp;
	float update_time;
	float light_padding0;
	float light_padding1;
	float light_padding2;
	float4 light_direction;				//Unit length, towards the light
	float4 light_color;					//Times its intensity
	float4 sky_color;
	float4 ground_color;
};

//Mirrors tfx_ribbon_t
struct tfx_ribbon {
	float3 position;
	uint age_width;						//Normalised age as a unorm16 in the low half, width as a half float in the high half
	uint2 quaternion;					//16 bit snorm: .x = X|Y, .y = Z|W
	uint start_index_flags;				//Segment start index in the low 24 bits, flags in the top 8
	uint emitter_index_phase_seed;		//Emitter index in the low 16 bits, phase offset seed in the high 16
	uint texture_indexes;				//[color ramp row << 24 | color ramp layer << 16 | image frame]
	uint intensity_gradient_map;		//Two 16 bit sscaled values
	uint curved_alpha;					//Curved alpha and sharpness, two 16 bit sscaled values
	uint scale;							//The parent effect's overall scale as a half float in the low 16 bits, the ribbon's hue overtime in turns as a half float in the high 16
};

//Mirrors tfx_ribbon_vertex_t
struct tfx_ribbon_vertex_row {
	float3 position;
	uint segment_index;					//[tessellation << 29 | tessellation index << 26 | side << 25 | position along the ribbon << 12 | intensity attenuation (0..2047)]
	float2 uv_offset_scale;
	uint ribbon_index;
	uint normal;						//Octahedral unit normal as two snorm16s, for tfx_ribbon_lit_vertex
};

//Mirrors tfx_gpu_ribbon_emitter_t, 128 bytes
struct tfx_ribbon_emitter {
	uint2 quaternion;
	uint lookup_offset;
	uint angle_type;					//[lighting << 8 | angle type]
	float3 position;
	float age;
	float3 captured_position;
	uint morph_segment_start_index;		//tfx_invalid_index when the emitter doesn't morph
	float noise_frequency;
	float noise_speed;
	float noise_phase_range;
	float noise_lock_rate;
	float3 fixed_angle_normal;
	uint sample_count_noise;			//[noise algorithm and octaves << 24 | sample count]
	uint start_frame_index;
	float lag_time;						//0 when the emitter isn't lagging, and lag_block must not be read
	uint lag_block;						//The lag ring's header row in the bucket's segments
	float alpha_threshold;
	float3 path_origin;					//Authored path start_point (P0)
	uint chord_axis;					//Octahedral-packed unit chord_axis
	float effect_scale;					//Parent effect overall_scale (width and axial perpendicular scale)
	float axial_scale;					//Live L / L0 for relative stretched ribbons
	float captured_axial_scale;			//Previous tick L / L0 for push.lerp interpolation
	uint endpoint_mode;					//0 = none, 1 = axial, 2 = uniform
};

//Mirrors tfx_animation_instance_t
struct tfx_animation_instance {
	float3 position;
	float scale;
	uint sprite_count;
	uint ribbon_count;
	uint frame_count;
	uint offset_into_sprite_data;
	uint offset_into_ribbon_data;
	uint info_index;
	float current_time;
	float animation_length_in_time;
	float tween;
	uint flags;
	uint frame;
	uint bookend_passes;				//[stop_loop << 24 | loop_count << 16 | max_pass << 8 | min_pass]
};

//Mirrors tfx_ribbon_instance_data_t, a baked ribbon
struct tfx_ribbon_instance_data {
	float4 position;					//w is the normalised age
	float width;
	uint start_index;
	uint flags;							//tfx_ribbon_flag_bits in bits 0..7, bookend wrap_pass in bits 8..15, hue in turns as f16 in bits 16..31
	uint captured_index;				//The same ribbon in the previous frame, tfx_invalid_index in its first
	uint2 quaternion;
	float scale;
	uint texture_indexes;
	uint intensity_gradient_map;
	uint curved_alpha;
	uint additional;					//[property index << 16 | lerp offset as a unorm16]
	uint phase_seed;
};

//Mirrors tfx_animation_ribbon_properties_t
struct tfx_animation_ribbon_properties {
	uint segment_count;
	uint sample_count;
	uint tessellation;
	uint shader_type;					//[lighting << 8 | angle type]
	uint color_ramp_index;
	uint segment_data_offset;
	float animation_frames;
	uint start_frame_index;
	uint flags;
	uint graph_lookup_offset;
	uint bucket_index;
	uint morph_segment_start_index;		//Absolute, tfx_invalid_index when the emitter doesn't morph
	float noise_frequency;
	float noise_speed;
	float noise_phase_range;
	float noise_lock_rate;
	uint noise_packed;
	uint layer;
	float alpha_threshold;
};

//Mirrors the editor's sprite_data_bb, one box per bounds group
struct tfx_bounding_box {
	float3 min_corner;
	float max_stretch;
	float3 max_corner;
	float padding;
};

//Mirrors tfx_push_constants_t in zest's impl_timelinefx.h, the live billboard draw's push constants
struct tfx_billboard_push {
	uint color_ramp_texture_index;
	uint image_data_index;
	uint properties_index;
	uint sampler_index;
	uint prev_billboards_index;
	uint index_offset;					//Added to every captured index, for a draw whose previous instances don't start at 0
	uint uniform_index;
};

//Mirrors the editor's tfx_sprite_sheet_push_t. It starts with tfx_billboard_push's fields so tfx_billboard_fragment serves both draws
struct tfx_baked_billboard_push {
	uint color_ramp_texture_index;
	uint image_data_index;
	uint properties_index;
	uint sampler_index;
	uint prev_billboards_index;
	uint index_offset;
	uint uniform_index;
	float ndc_offset_x;					//Clip space offsets for drawing a seamless sprite sheet's neighbouring tiles
	float ndc_offset_y;
};

//Mirrors tfx_ribbon_bucket_globals_t, the push constants of all three ribbon passes, set per bucket by the library
struct tfx_ribbon_bucket_globals {
	float4 camera_position;
	uint segment_count;
	uint tessellation;
	uint index_offset;
	uint vertex_offset;
	uint ribbon_count;
	uint ribbon_offset;
	uint segment_offset;
	uint uniform_index;
	uint emitters_index;
	uint graphs_index;
	uint ribbons_index;
	uint ribbon_segments_index;
	uint vertexes_index;
	uint indexes_index;
	uint image_data_index;
	uint sampler_index;
	uint particle_texture_index;
	uint color_ramp_texture_index;
	float lerp;
	float time;
	float ndc_offset_x;
	float ndc_offset_y;
	uint emitter_offset;
	uint padding;
};

//Mirrors tfx_sprite_data_push_t, for the sprite playback and the sprite bounds
struct tfx_sprite_data_push {
	uint animation_instances_total;
	uint billboards_total;
	uint animated_shapes;
	uint offsets_index;
	uint animation_instances_index;
	uint billboards_index;
	uint sprite_data_index;
	uint image_data_index;
	uint emitter_properties_index;
	uint bounding_boxes_index;
	uint2 padding;
};

//Mirrors tfx_ribbon_data_push_t
struct tfx_ribbon_data_push {
	uint animation_instances_total;
	uint ribbons_total;
	uint offsets_index;
	uint animation_instances_index;
	uint ribbon_data_index;
	uint ribbon_output_index;
	uint ribbon_properties_index;
	uint padding;
};

//Mirrors the editor's ribbon_bb_push_t
struct tfx_ribbon_bounds_push {
	uint ribbons_total;
	uint animation_instances_index;
	uint ribbon_data_index;
	uint ribbon_segments_index;
	uint ribbon_properties_index;
	uint bounding_boxes_index;
	uint graphs_index;
};

//--- Binding_macros

//-D TFX_FIXED_BINDINGS gives every target the four fixed raw buffers WGSL always uses, for D3D11, SDL_gpu, OpenGL and anything else without
//descriptor arrays. It has no push constants on any target: each block is a uniform buffer
#if defined(TFX_FIXED_BINDINGS)
#define TFX_FIXED_CASES case wgsl: case hlsl: case glsl: case spirv:
#define TFX_BINDLESS_ACCESS
#define TFX_UNIFORM_PUSH_CASES case wgsl: case hlsl: case glsl: case spirv:
#else
#define TFX_FIXED_CASES case wgsl:
//GLSL needs the extension to index runtime descriptor arrays, and Slang only emits it from a function, never from the declarations
#define TFX_BINDLESS_ACCESS __glsl_extension(GL_EXT_nonuniform_qualifier)
#define TFX_UNIFORM_PUSH_CASES case wgsl:
#endif

//OpenGL has only combined image samplers. -D TFX_COMBINED_SAMPLERS gives SPIR-V them too, which SDL_gpu's Vulkan backend needs
#if defined(TFX_COMBINED_SAMPLERS)
#define TFX_COMBINED_SAMPLER_CASES case glsl: case spirv:
#else
#define TFX_COMBINED_SAMPLER_CASES case glsl:
#endif

//The fixed binding classes. Slot n of a class is SPIR-V binding <class>_BINDING + n in set <class>_SPACE, and HLSL register <letter>n in
//space <class>_SPACE. Each entry point's slots in a class count up from 0. The defaults put everything in set and space 0 with no two
//classes a vertex and fragment pair, or a compute pass, uses sharing a binding. Override any of them with -D
#ifndef TFX_VERTEX_READ_SPACE
#define TFX_VERTEX_READ_SPACE 0
#endif
#ifndef TFX_VERTEX_READ_BINDING
#define TFX_VERTEX_READ_BINDING 0
#endif
#ifndef TFX_VERTEX_UNIFORM_SPACE
#define TFX_VERTEX_UNIFORM_SPACE 0
#endif
#ifndef TFX_VERTEX_UNIFORM_BINDING
#define TFX_VERTEX_UNIFORM_BINDING 5
#endif
#ifndef TFX_FRAGMENT_TEXTURE_SPACE
#define TFX_FRAGMENT_TEXTURE_SPACE 0
#endif
#ifndef TFX_FRAGMENT_TEXTURE_BINDING
#define TFX_FRAGMENT_TEXTURE_BINDING 7
#endif
#ifndef TFX_FRAGMENT_SAMPLER_SPACE
#define TFX_FRAGMENT_SAMPLER_SPACE 0
#endif
#ifndef TFX_FRAGMENT_SAMPLER_BINDING
#define TFX_FRAGMENT_SAMPLER_BINDING 9
#endif
#ifndef TFX_FRAGMENT_UNIFORM_SPACE
#define TFX_FRAGMENT_UNIFORM_SPACE 0
#endif
#ifndef TFX_FRAGMENT_UNIFORM_BINDING
#define TFX_FRAGMENT_UNIFORM_BINDING 10
#endif
#ifndef TFX_COMPUTE_WRITE_SPACE
#define TFX_COMPUTE_WRITE_SPACE 0
#endif
#ifndef TFX_COMPUTE_WRITE_BINDING
#define TFX_COMPUTE_WRITE_BINDING 0
#endif
#ifndef TFX_COMPUTE_READ_SPACE
#define TFX_COMPUTE_READ_SPACE 0
#endif
#ifndef TFX_COMPUTE_READ_BINDING
#define TFX_COMPUTE_READ_BINDING 2
#endif
#ifndef TFX_COMPUTE_UNIFORM_SPACE
#define TFX_COMPUTE_UNIFORM_SPACE 0
#endif
#ifndef TFX_COMPUTE_UNIFORM_BINDING
#define TFX_COMPUTE_UNIFORM_BINDING 6
#endif

#define TFX_PASTE(first, second) first##second
#define TFX_PASTE_EXPANDED(first, second) TFX_PASTE(first, second)
//Slang makes register tN, uN and bN all [[buffer(N)]] on Metal, ignoring spaces, so -D TFX_METAL_SLOTS gives the buffer classes that
//would collide their own tens there: vertex uniforms and compute reads from 10, the compute uniform at 20
#if defined(TFX_METAL_SLOTS)
#define TFX_VERTEX_READ_TENS
#define TFX_VERTEX_UNIFORM_TENS 1
#define TFX_FRAGMENT_TEXTURE_TENS
#define TFX_FRAGMENT_SAMPLER_TENS
#define TFX_FRAGMENT_UNIFORM_TENS
#define TFX_COMPUTE_WRITE_TENS
#define TFX_COMPUTE_READ_TENS 1
#define TFX_COMPUTE_UNIFORM_TENS 2
#define TFX_FIXED_SLOT(resource_class, slot) TFX_PASTE_EXPANDED(TFX_##resource_class##_TENS, slot)
#else
#define TFX_FIXED_SLOT(resource_class, slot) slot
#endif
//fxc has no register spaces, but Slang leaves space0 out of what it emits, so the defaults compile for D3D11
#if defined(TFX_FIXED_BINDINGS)
#define TFX_FIXED_REGISTER(letter, slot, space_index) : register(TFX_PASTE(letter, slot), TFX_PASTE_EXPANDED(space, space_index))
#else
#define TFX_FIXED_REGISTER(letter, slot, space_index)
#endif
//TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_pool, COMPUTE_WRITE, u, 0) is slot 0 of the compute write class, register u0
#define TFX_FIXED_DECLARE(type, name, resource_class, letter, slot) [[vk::binding(TFX_##resource_class##_BINDING + slot, TFX_##resource_class##_SPACE)]] type name TFX_FIXED_REGISTER(letter, TFX_FIXED_SLOT(resource_class, slot), TFX_##resource_class##_SPACE)

//A kernel's push constants as a uniform buffer, for the targets in TFX_UNIFORM_PUSH_CASES, moved along per dispatch. Host entry points
//declare their twin with it too. Without the define the register keeps it out of Metal's buffer slots
#if defined(TFX_FIXED_BINDINGS)
#define TFX_UNIFORM_PUSH(type, name) TFX_FIXED_DECLARE(ConstantBuffer<type>, name, COMPUTE_UNIFORM, b, 0)
#else
#define TFX_UNIFORM_PUSH(type, name) [[vk::binding(TFX_COMPUTE_UNIFORM_BINDING, TFX_COMPUTE_UNIFORM_SPACE)]] ConstantBuffer<type> name : register(b15)
#endif

//The bindless model's D3D registers: each descriptor array at register 0 of its own space, so a root signature can be built from
//the table in Shaders/readme.md. The render push constants are left to Slang, explicit ones would move Metal's buffer slots
#if defined(TFX_FIXED_BINDINGS)
#define TFX_BINDLESS_REGISTER(name, space)
#else
#define TFX_BINDLESS_REGISTER(name, space) : register(name, space)
#endif

//--- Resource_bindings

//Every resource declaration is here, the kernel's first: Metal numbers buffer slots in declaration order, which makes its push constants and table buffer(0) and buffer(1)
//Bindings are shared on purpose here: the bindless arrays alias each other, and a host entry point's push constants take the library's binding
#pragma warning(disable: 39001)

//---- The kernel's push constants

//Only the library's entry point reads these, so a host's entry point can declare its own push constants
[[vk::push_constant]] ConstantBuffer<tfx_gpu_particle_push> tfx_push_constants TFX_BINDLESS_REGISTER(b0, space0);
TFX_UNIFORM_PUSH(tfx_gpu_particle_push, tfx_uniform_push_constants);

//---- The kernel's bindless arrays

//The pool's hot, cold and noise sections can be views of one buffer, as can the frame's arrays
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_gpu_particle_hot> hot_buffers[] TFX_BINDLESS_REGISTER(u0, space1);
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_gpu_particle_cold> cold_buffers[] TFX_BINDLESS_REGISTER(u0, space2);
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_gpu_particle_noise> noise_buffers[] TFX_BINDLESS_REGISTER(u0, space3);
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_instance> instance_buffers[] TFX_BINDLESS_REGISTER(u0, space4);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_particle_spawn> spawn_buffers[] TFX_BINDLESS_REGISTER(t0, space2);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_particle_dispatch> dispatch_buffers[] TFX_BINDLESS_REGISTER(t0, space3);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_particle_tick> tick_buffers[] TFX_BINDLESS_REGISTER(t0, space4);
//The force rows after the tick records, the same buffer as tick_buffers
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_particle_force> force_buffers[] TFX_BINDLESS_REGISTER(t0, space5);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_particle_vortex_fluctuation> fluctuation_buffers[] TFX_BINDLESS_REGISTER(t0, space6);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_graph_data> graph_buffers[] TFX_BINDLESS_REGISTER(t0, space7);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_location> location_buffers[] TFX_BINDLESS_REGISTER(t0, space8);
//A generated tick's spawn block, runs and multipliers, 64 byte rows of the same buffer as tick_buffers
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_block_a> spawn_block_a_buffers[] TFX_BINDLESS_REGISTER(t0, space9);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_block_b> spawn_block_b_buffers[] TFX_BINDLESS_REGISTER(t0, space10);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_block_c> spawn_block_c_buffers[] TFX_BINDLESS_REGISTER(t0, space11);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_block_d> spawn_block_d_buffers[] TFX_BINDLESS_REGISTER(t0, space12);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_block_e> spawn_block_e_buffers[] TFX_BINDLESS_REGISTER(t0, space13);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_run> spawn_run_buffers[] TFX_BINDLESS_REGISTER(t0, space14);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_gpu_spawn_multipliers> spawn_multipliers_buffers[] TFX_BINDLESS_REGISTER(t0, space15);

//---- The kernel's Metal buffer table

//Metal has no descriptor arrays: there each push constant buffer index is a slot in this argument buffer of gpuAddress values
#ifndef TFX_METAL_BUFFER_COUNT
#define TFX_METAL_BUFFER_COUNT 16
#endif
struct tfx_metal_buffer_table {
	RWByteAddressBuffer buffers[TFX_METAL_BUFFER_COUNT];
};
ParameterBlock<tfx_metal_buffer_table> tfx_metal_buffers;

//---- The kernel's fixed raw buffers

//The four buffers of the one-buffer setup, for WGSL (no descriptor arrays, 8 storage buffers) and TFX_FIXED_BINDINGS. These ignore the indexes
TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_pool, COMPUTE_WRITE, u, 0);
TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_instances, COMPUTE_WRITE, u, 1);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_graphs, COMPUTE_READ, t, 0);
//The frame's upload: dispatches at its start, then the tick, location and spawn arrays at their bases
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_upload, COMPUTE_READ, t, 1);

//The C sizes of the rows the raw paths read, which pack members as C does, whose Load/Store pack members as C does where a Metal float3 would take 16 bytes
static const uint tfx_hot_row_bytes = 32;
static const uint tfx_cold_row_bytes = 64;
static const uint tfx_noise_row_bytes = 16;
static const uint tfx_instance_row_bytes = 48;
static const uint tfx_spawn_row_bytes = 112;
static const uint tfx_spawn_cold_offset = 32;
static const uint tfx_spawn_noise_offset = 96;
static const uint tfx_dispatch_row_bytes = 128;
static const uint tfx_location_row_bytes = 32;
static const uint tfx_tick_row_bytes = 64;
static const uint tfx_graph_row_bytes = 48;
//offsetof(tfx_gpu_spawn_run_t, first_spawn)
static const uint tfx_spawn_run_first_spawn_offset = 4;
//offsetof(tfx_gpu_particle_cold_t, ...) for optional draw fields loaded inside their dispatch flag branches
static const uint tfx_cold_random_color_offset = 32;
static const uint tfx_cold_spin_offset = 40;
static const uint tfx_cold_image_start_frame_offset = 52;

//---- The render passes' push constants, one block per pass

//Under TFX_FIXED_BINDINGS the billboard draws take tfx_fixed_draw in place of theirs, which are all indexes but for the offsets, and the
//ribbon and playback blocks are uniform buffers in the fixed render bindings
[[vk::push_constant]] ConstantBuffer<tfx_billboard_push> tfx_billboard_push_constants;
[[vk::push_constant]] ConstantBuffer<tfx_baked_billboard_push> tfx_baked_billboard_push_constants;
#if !defined(TFX_FIXED_BINDINGS)
[[vk::push_constant]] ConstantBuffer<tfx_ribbon_bucket_globals> tfx_ribbon_push_constants;
[[vk::push_constant]] ConstantBuffer<tfx_sprite_data_push> tfx_sprite_data_push_constants;
[[vk::push_constant]] ConstantBuffer<tfx_ribbon_data_push> tfx_ribbon_data_push_constants;
#endif
[[vk::push_constant]] ConstantBuffer<tfx_ribbon_bounds_push> tfx_ribbon_bounds_push_constants;

//---- The render passes' bindless arrays

//Every buffer, image and push constant block the draw and playback passes use. The descriptor layout is the editor's: samplers at
//binding 0, images at 3, storage buffers at 5 and uniform buffers at 7, each an array indexed from the push constants
[[vk::binding(0, 0)]] SamplerState tfx_samplers[] TFX_BINDLESS_REGISTER(s0, space1);
[[vk::binding(3, 0)]] Texture2DArray tfx_images[] TFX_BINDLESS_REGISTER(t0, space1);
[[vk::binding(7, 0)]] ConstantBuffer<tfx_view_uniforms> tfx_view_uniform_buffers[] TFX_BINDLESS_REGISTER(b0, space1);
[[vk::binding(7, 0)]] ConstantBuffer<tfx_lit_view_uniforms> tfx_lit_view_uniform_buffers[] TFX_BINDLESS_REGISTER(b0, space2);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_instance> tfx_instance_buffers[] TFX_BINDLESS_REGISTER(t0, space16);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_image_data> tfx_image_data_buffers[] TFX_BINDLESS_REGISTER(t0, space17);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_emitter_properties> tfx_emitter_properties_buffers[] TFX_BINDLESS_REGISTER(t0, space18);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_ribbon> tfx_ribbon_buffers[] TFX_BINDLESS_REGISTER(t0, space19);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_ribbon_emitter> tfx_ribbon_emitter_buffers[] TFX_BINDLESS_REGISTER(t0, space20);
[[vk::binding(5, 0)]] StructuredBuffer<uint4> tfx_ribbon_segment_buffers[] TFX_BINDLESS_REGISTER(t0, space21);
[[vk::binding(5, 0)]] StructuredBuffer<uint> tfx_offset_buffers[] TFX_BINDLESS_REGISTER(t0, space22);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_animation_instance> tfx_animation_instance_buffers[] TFX_BINDLESS_REGISTER(t0, space23);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_ribbon_instance_data> tfx_baked_ribbon_buffers[] TFX_BINDLESS_REGISTER(t0, space24);
[[vk::binding(5, 0)]] StructuredBuffer<tfx_animation_ribbon_properties> tfx_ribbon_properties_buffers[] TFX_BINDLESS_REGISTER(t0, space25);
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_ribbon> tfx_ribbon_output_buffers[] TFX_BINDLESS_REGISTER(u0, space5);
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_ribbon_vertex_row> tfx_ribbon_vertex_buffers[] TFX_BINDLESS_REGISTER(u0, space6);
[[vk::binding(5, 0)]] RWStructuredBuffer<uint> tfx_ribbon_index_buffers[] TFX_BINDLESS_REGISTER(u0, space7);
[[vk::binding(5, 0)]] RWStructuredBuffer<tfx_bounding_box> tfx_bounding_box_buffers[] TFX_BINDLESS_REGISTER(u0, space8);

//--- Fixed_render_bindings

//Each entry point's own resources under TFX_FIXED_BINDINGS, picked by -D TFX_ENTRY_<entry point>, for example -D TFX_ENTRY_tfx_billboard_vertex.
//Its slots in each class count up from 0 in the order SDL_gpu wants: textures, then read only buffers, then read write buffers, then
//uniforms. What an entry point doesn't read is declared without a binding so the module still compiles, and Slang leaves it out. Every
//buffer is raw, read at the C size of its rows, because some APIs only give raw views (SDL_gpu on D3D12). Every shape is in one atlas, so
//the bindless image index is ignored
#if defined(TFX_FIXED_BINDINGS)
//SV_InstanceID leaves out the draw's first instance on D3D11 and D3D12, and Slang reads it as gl_InstanceIndex - gl_BaseInstance on
//Vulkan, so it comes in here with the billboard push constants that aren't indexes
struct tfx_fixed_draw_constants {
	uint instance_offset;
	uint index_offset;
	float ndc_offset_x;
	float ndc_offset_y;
};

static const uint tfx_image_data_row_bytes = 48;
static const uint tfx_emitter_properties_row_bytes = 32;
static const uint tfx_ribbon_row_bytes = 48;
static const uint tfx_ribbon_segment_row_bytes = 16;
static const uint tfx_ribbon_segment_frame_offset = 12;
static const uint tfx_ribbon_vertex_row_bytes = 32;
static const uint tfx_ribbon_emitter_row_bytes = 128;
static const uint tfx_ribbon_alpha_threshold_offset = 92;
static const uint tfx_ribbon_endpoint_offset = 96;
static const uint tfx_ribbon_angle_type_offset = 12;
static const uint tfx_animation_instance_row_bytes = 64;
static const uint tfx_baked_ribbon_row_bytes = 64;
static const uint tfx_ribbon_properties_row_bytes = 76;

#if defined(TFX_ENTRY_tfx_billboard_lit_fragment) || defined(TFX_ENTRY_tfx_billboard_lit_cutout_fragment) || defined(TFX_ENTRY_tfx_ribbon_lit_fragment) || defined(TFX_ENTRY_tfx_ribbon_lit_cutout_fragment)
#define TFX_LIT_FRAGMENT_ENTRY
#endif

#if defined(TFX_ENTRY_tfx_billboard_vertex) || defined(TFX_ENTRY_tfx_billboard_lit_vertex)
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_draw_instances, VERTEX_READ, t, 0);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_instance_rows, VERTEX_READ, t, 1);				//The previous instances
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_image_data, VERTEX_READ, t, 2);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_emitter_properties, VERTEX_READ, t, 3);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_view_uniforms>, tfx_fixed_view, VERTEX_UNIFORM, b, 0);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_fixed_draw_constants>, tfx_fixed_draw, VERTEX_UNIFORM, b, 1);
#define TFX_DECLARED_DRAW_INSTANCES
#define TFX_DECLARED_INSTANCE_ROWS
#define TFX_DECLARED_IMAGE_DATA
#define TFX_DECLARED_EMITTER_PROPERTIES
#define TFX_DECLARED_VIEW
#define TFX_DECLARED_DRAW
#elif defined(TFX_ENTRY_tfx_billboard_baked_vertex) || defined(TFX_ENTRY_tfx_billboard_baked_lit_vertex)
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_draw_instances, VERTEX_READ, t, 0);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_image_data, VERTEX_READ, t, 1);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_emitter_properties, VERTEX_READ, t, 2);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_view_uniforms>, tfx_fixed_view, VERTEX_UNIFORM, b, 0);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_fixed_draw_constants>, tfx_fixed_draw, VERTEX_UNIFORM, b, 1);
#define TFX_DECLARED_DRAW_INSTANCES
#define TFX_DECLARED_IMAGE_DATA
#define TFX_DECLARED_EMITTER_PROPERTIES
#define TFX_DECLARED_VIEW
#define TFX_DECLARED_DRAW
#elif defined(TFX_ENTRY_tfx_billboard_fragment) || defined(TFX_ENTRY_tfx_billboard_cutout_fragment) || defined(TFX_ENTRY_tfx_ribbon_fragment) || defined(TFX_ENTRY_tfx_ribbon_cutout_fragment) || defined(TFX_LIT_FRAGMENT_ENTRY)
//Combined samplers take the texture's slot, and the color ramps get a sampler of their own there though they're only loaded
TFX_FIXED_DECLARE(Texture2DArray, tfx_fixed_particle_images, FRAGMENT_TEXTURE, t, 0);				//The shape atlas
TFX_FIXED_DECLARE(Texture2DArray, tfx_fixed_color_ramps, FRAGMENT_TEXTURE, t, 1);
TFX_FIXED_DECLARE(SamplerState, tfx_fixed_sampler, FRAGMENT_SAMPLER, s, 0);
TFX_FIXED_DECLARE(Sampler2DArray, tfx_fixed_combined_particle_images, FRAGMENT_TEXTURE, t, 0);
TFX_FIXED_DECLARE(Sampler2DArray, tfx_fixed_combined_color_ramps, FRAGMENT_TEXTURE, t, 1);
#define TFX_DECLARED_IMAGES
#if defined(TFX_LIT_FRAGMENT_ENTRY)
TFX_FIXED_DECLARE(ConstantBuffer<tfx_lit_view_uniforms>, tfx_fixed_lit_view, FRAGMENT_UNIFORM, b, 0);
#define TFX_DECLARED_LIT_VIEW
#endif
#elif defined(TFX_ENTRY_tfx_ribbon_compute) || defined(TFX_ENTRY_tfx_trail_compute)
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbon_emitters, COMPUTE_READ, t, 0);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_graph_rows, COMPUTE_READ, t, 1);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbons, COMPUTE_READ, t, 2);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbon_segments, COMPUTE_READ, t, 3);
TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_ribbon_vertex_output, COMPUTE_WRITE, u, 0);
TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_ribbon_index_output, COMPUTE_WRITE, u, 1);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_ribbon_bucket_globals>, tfx_ribbon_push_constants, COMPUTE_UNIFORM, b, 0);
#define TFX_DECLARED_RIBBON_EMITTERS
#define TFX_DECLARED_GRAPH_ROWS
#define TFX_DECLARED_RIBBONS
#define TFX_DECLARED_RIBBON_SEGMENTS
#define TFX_DECLARED_RIBBON_GEOMETRY_OUTPUT
#define TFX_DECLARED_RIBBON_PUSH
#elif defined(TFX_ENTRY_tfx_ribbon_vertex) || defined(TFX_ENTRY_tfx_ribbon_lit_vertex)
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbon_vertices, VERTEX_READ, t, 0);				//The vertexes tfx_ribbon_compute wrote
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbons, VERTEX_READ, t, 1);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbon_emitters, VERTEX_READ, t, 2);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_graph_rows, VERTEX_READ, t, 3);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_image_data, VERTEX_READ, t, 4);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_view_uniforms>, tfx_fixed_view, VERTEX_UNIFORM, b, 0);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_ribbon_bucket_globals>, tfx_ribbon_push_constants, VERTEX_UNIFORM, b, 1);
#define TFX_DECLARED_RIBBON_VERTICES
#define TFX_DECLARED_RIBBONS
#define TFX_DECLARED_RIBBON_EMITTERS
#define TFX_DECLARED_GRAPH_ROWS
#define TFX_DECLARED_IMAGE_DATA
#define TFX_DECLARED_VIEW
#define TFX_DECLARED_RIBBON_PUSH
#elif defined(TFX_ENTRY_tfx_sprite_playback)
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_offsets, COMPUTE_READ, t, 0);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_animation_instances, COMPUTE_READ, t, 1);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_instance_rows, COMPUTE_READ, t, 2);				//The baked sprites
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_emitter_properties, COMPUTE_READ, t, 3);
TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_instance_output, COMPUTE_WRITE, u, 0);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_sprite_data_push>, tfx_sprite_data_push_constants, COMPUTE_UNIFORM, b, 0);
#define TFX_DECLARED_OFFSETS
#define TFX_DECLARED_ANIMATION_INSTANCES
#define TFX_DECLARED_INSTANCE_ROWS
#define TFX_DECLARED_EMITTER_PROPERTIES
#define TFX_DECLARED_INSTANCE_OUTPUT
#define TFX_DECLARED_SPRITE_DATA_PUSH
#elif defined(TFX_ENTRY_tfx_ribbon_playback)
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_offsets, COMPUTE_READ, t, 0);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_animation_instances, COMPUTE_READ, t, 1);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_baked_ribbons, COMPUTE_READ, t, 2);
TFX_FIXED_DECLARE(ByteAddressBuffer, tfx_fixed_ribbon_properties, COMPUTE_READ, t, 3);
TFX_FIXED_DECLARE(RWByteAddressBuffer, tfx_fixed_ribbon_output, COMPUTE_WRITE, u, 0);
TFX_FIXED_DECLARE(ConstantBuffer<tfx_ribbon_data_push>, tfx_ribbon_data_push_constants, COMPUTE_UNIFORM, b, 0);
#define TFX_DECLARED_OFFSETS
#define TFX_DECLARED_ANIMATION_INSTANCES
#define TFX_DECLARED_BAKED_RIBBONS
#define TFX_DECLARED_RIBBON_PROPERTIES
#define TFX_DECLARED_RIBBON_OUTPUT
#define TFX_DECLARED_RIBBON_DATA_PUSH
#endif

#ifndef TFX_DECLARED_DRAW_INSTANCES
ByteAddressBuffer tfx_fixed_draw_instances;
#endif
#ifndef TFX_DECLARED_INSTANCE_ROWS
ByteAddressBuffer tfx_fixed_instance_rows;
#endif
#ifndef TFX_DECLARED_IMAGE_DATA
ByteAddressBuffer tfx_fixed_image_data;
#endif
#ifndef TFX_DECLARED_EMITTER_PROPERTIES
ByteAddressBuffer tfx_fixed_emitter_properties;
#endif
#ifndef TFX_DECLARED_VIEW
ConstantBuffer<tfx_view_uniforms> tfx_fixed_view;
#endif
#ifndef TFX_DECLARED_LIT_VIEW
ConstantBuffer<tfx_lit_view_uniforms> tfx_fixed_lit_view;
#endif
#ifndef TFX_DECLARED_DRAW
ConstantBuffer<tfx_fixed_draw_constants> tfx_fixed_draw;
#endif
#ifndef TFX_DECLARED_IMAGES
Texture2DArray tfx_fixed_particle_images;
Texture2DArray tfx_fixed_color_ramps;
SamplerState tfx_fixed_sampler;
Sampler2DArray tfx_fixed_combined_particle_images;
Sampler2DArray tfx_fixed_combined_color_ramps;
#endif
#ifndef TFX_DECLARED_RIBBON_EMITTERS
ByteAddressBuffer tfx_fixed_ribbon_emitters;
#endif
#ifndef TFX_DECLARED_GRAPH_ROWS
ByteAddressBuffer tfx_fixed_graph_rows;
#endif
#ifndef TFX_DECLARED_RIBBONS
ByteAddressBuffer tfx_fixed_ribbons;
#endif
#ifndef TFX_DECLARED_RIBBON_SEGMENTS
ByteAddressBuffer tfx_fixed_ribbon_segments;
#endif
#ifndef TFX_DECLARED_RIBBON_GEOMETRY_OUTPUT
RWByteAddressBuffer tfx_fixed_ribbon_vertex_output;
RWByteAddressBuffer tfx_fixed_ribbon_index_output;
#endif
#ifndef TFX_DECLARED_RIBBON_VERTICES
ByteAddressBuffer tfx_fixed_ribbon_vertices;
#endif
#ifndef TFX_DECLARED_OFFSETS
ByteAddressBuffer tfx_fixed_offsets;
#endif
#ifndef TFX_DECLARED_ANIMATION_INSTANCES
ByteAddressBuffer tfx_fixed_animation_instances;
#endif
#ifndef TFX_DECLARED_INSTANCE_OUTPUT
RWByteAddressBuffer tfx_fixed_instance_output;
#endif
#ifndef TFX_DECLARED_BAKED_RIBBONS
ByteAddressBuffer tfx_fixed_baked_ribbons;
#endif
#ifndef TFX_DECLARED_RIBBON_PROPERTIES
ByteAddressBuffer tfx_fixed_ribbon_properties;
#endif
#ifndef TFX_DECLARED_RIBBON_OUTPUT
RWByteAddressBuffer tfx_fixed_ribbon_output;
#endif
#ifndef TFX_DECLARED_RIBBON_PUSH
ConstantBuffer<tfx_ribbon_bucket_globals> tfx_ribbon_push_constants;
#endif
#ifndef TFX_DECLARED_SPRITE_DATA_PUSH
ConstantBuffer<tfx_sprite_data_push> tfx_sprite_data_push_constants;
#endif
#ifndef TFX_DECLARED_RIBBON_DATA_PUSH
ConstantBuffer<tfx_ribbon_data_push> tfx_ribbon_data_push_constants;
#endif

#else
#define TFX_RIBBON_EMITTER_ROW(buffer_index, row) tfx_ribbon_emitter_buffers[buffer_index][row]
#endif

//--- Render_access

//The render passes' tfx_load_* and tfx_store_* functions, each holding every binding model
#if defined(TFX_FIXED_BINDINGS)
tfx_view_uniforms tfx_load_view(uint buffer_index) {
	return tfx_fixed_view;
}

tfx_lit_view_uniforms tfx_load_lit_view(uint buffer_index) {
	return tfx_fixed_lit_view;
}

tfx_instance tfx_load_draw_instance(uint instance_id) {
	return tfx_fixed_draw_instances.Load<tfx_instance>((instance_id + tfx_fixed_draw.instance_offset) * tfx_instance_row_bytes);
}

tfx_ribbon_vertex_row tfx_load_draw_ribbon_vertex(uint vertex_id) {
	return tfx_fixed_ribbon_vertices.Load<tfx_ribbon_vertex_row>(vertex_id * tfx_ribbon_vertex_row_bytes);
}

tfx_instance tfx_load_instance_row(uint buffer_index, uint row) {
	return tfx_fixed_instance_rows.Load<tfx_instance>(row * tfx_instance_row_bytes);
}

void tfx_store_instance_row(uint buffer_index, uint row, tfx_instance instance) {
	tfx_fixed_instance_output.Store<tfx_instance>(row * tfx_instance_row_bytes, instance);
}

tfx_image_data tfx_load_image_data(uint buffer_index, uint row) {
	return tfx_fixed_image_data.Load<tfx_image_data>(row * tfx_image_data_row_bytes);
}

tfx_emitter_properties tfx_load_emitter_properties(uint buffer_index, uint row) {
	return tfx_fixed_emitter_properties.Load<tfx_emitter_properties>(row * tfx_emitter_properties_row_bytes);
}

tfx_gpu_graph_data tfx_load_graph_row(uint buffer_index, uint row) {
	return tfx_fixed_graph_rows.Load<tfx_gpu_graph_data>(row * tfx_graph_row_bytes);
}

tfx_ribbon tfx_load_ribbon(uint buffer_index, uint row) {
	return tfx_fixed_ribbons.Load<tfx_ribbon>(row * tfx_ribbon_row_bytes);
}

void tfx_store_ribbon(uint buffer_index, uint row, tfx_ribbon ribbon) {
	tfx_fixed_ribbon_output.Store<tfx_ribbon>(row * tfx_ribbon_row_bytes, ribbon);
}

float3 tfx_load_ribbon_segment(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_segments.Load<float3>(row * tfx_ribbon_segment_row_bytes);
}

uint tfx_load_ribbon_segment_frame(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_segments.Load<uint>(row * tfx_ribbon_segment_row_bytes + tfx_ribbon_segment_frame_offset);
}

uint4 tfx_load_ribbon_segment_row(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_segments.Load<uint4>(row * tfx_ribbon_segment_row_bytes);
}

//One of the two 8 byte halves of a segment row
uint2 tfx_load_ribbon_segment_half(uint buffer_index, uint row, uint second_half) {
	return tfx_fixed_ribbon_segments.Load<uint2>(row * tfx_ribbon_segment_row_bytes + second_half * 8);
}

void tfx_store_ribbon_vertex(uint buffer_index, uint row, tfx_ribbon_vertex_row vertex) {
	tfx_fixed_ribbon_vertex_output.Store<tfx_ribbon_vertex_row>(row * tfx_ribbon_vertex_row_bytes, vertex);
}

void tfx_store_ribbon_triangle(uint buffer_index, uint row, uint3 triangle) {
	tfx_fixed_ribbon_index_output.Store3(row * 4, triangle);
}

void tfx_store_ribbon_index4(uint buffer_index, uint row, uint4 indices) {
	tfx_fixed_ribbon_index_output.Store4(row * 4, indices);
}

uint tfx_load_offset(uint buffer_index, uint row) {
	return tfx_fixed_offsets.Load<uint>(row * 4);
}

tfx_animation_instance tfx_load_animation_instance(uint buffer_index, uint row) {
	return tfx_fixed_animation_instances.Load<tfx_animation_instance>(row * tfx_animation_instance_row_bytes);
}

tfx_ribbon_instance_data tfx_load_baked_ribbon(uint buffer_index, uint row) {
	return tfx_fixed_baked_ribbons.Load<tfx_ribbon_instance_data>(row * tfx_baked_ribbon_row_bytes);
}

tfx_animation_ribbon_properties tfx_load_ribbon_properties(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_properties.Load<tfx_animation_ribbon_properties>(row * tfx_ribbon_properties_row_bytes);
}

float4 tfx_sample_particle_image(uint image_index, uint sampler_index, float3 tex_coord) {
	__target_switch {
	TFX_COMBINED_SAMPLER_CASES return tfx_fixed_combined_particle_images.Sample(tex_coord);
	default: return tfx_fixed_particle_images.Sample(tfx_fixed_sampler, tex_coord);
	}
}

float4 tfx_load_color_ramp(uint texture_index, int3 texel) {
	__target_switch {
	TFX_COMBINED_SAMPLER_CASES return tfx_fixed_combined_color_ramps.Load(int4(texel, 0));
	default: return tfx_fixed_color_ramps.Load(int4(texel, 0));
	}
}

tfx_billboard_push tfx_billboard_entry_push() {
	tfx_billboard_push push = {};
	push.index_offset = tfx_fixed_draw.index_offset;
	return push;
}

tfx_baked_billboard_push tfx_baked_billboard_entry_push() {
	tfx_baked_billboard_push push = {};
	push.ndc_offset_x = tfx_fixed_draw.ndc_offset_x;
	push.ndc_offset_y = tfx_fixed_draw.ndc_offset_y;
	return push;
}
#else
TFX_BINDLESS_ACCESS tfx_view_uniforms tfx_load_view(uint buffer_index) {
	return tfx_view_uniform_buffers[buffer_index];
}

TFX_BINDLESS_ACCESS tfx_lit_view_uniforms tfx_load_lit_view(uint buffer_index) {
	return tfx_lit_view_uniform_buffers[buffer_index];
}

TFX_BINDLESS_ACCESS tfx_instance tfx_load_instance_row(uint buffer_index, uint row) {
	return tfx_instance_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS void tfx_store_instance_row(uint buffer_index, uint row, tfx_instance instance) {
	instance_buffers[buffer_index][row] = instance;
}

TFX_BINDLESS_ACCESS tfx_image_data tfx_load_image_data(uint buffer_index, uint row) {
	return tfx_image_data_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS tfx_emitter_properties tfx_load_emitter_properties(uint buffer_index, uint row) {
	return tfx_emitter_properties_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS tfx_gpu_graph_data tfx_load_graph_row(uint buffer_index, uint row) {
	return graph_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS tfx_ribbon tfx_load_ribbon(uint buffer_index, uint row) {
	return tfx_ribbon_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS void tfx_store_ribbon(uint buffer_index, uint row, tfx_ribbon ribbon) {
	tfx_ribbon_output_buffers[buffer_index][row] = ribbon;
}

TFX_BINDLESS_ACCESS float3 tfx_load_ribbon_segment(uint buffer_index, uint row) {
	return asfloat(tfx_ribbon_segment_buffers[buffer_index][row].xyz);
}

TFX_BINDLESS_ACCESS uint tfx_load_ribbon_segment_frame(uint buffer_index, uint row) {
	return tfx_ribbon_segment_buffers[buffer_index][row].w;
}

TFX_BINDLESS_ACCESS uint4 tfx_load_ribbon_segment_row(uint buffer_index, uint row) {
	return tfx_ribbon_segment_buffers[buffer_index][row];
}

//One of the two 8 byte halves of a segment row
TFX_BINDLESS_ACCESS uint2 tfx_load_ribbon_segment_half(uint buffer_index, uint row, uint second_half) {
	const uint4 segment = tfx_ribbon_segment_buffers[buffer_index][row];
	return second_half != 0 ? segment.zw : segment.xy;
}

TFX_BINDLESS_ACCESS void tfx_store_ribbon_vertex(uint buffer_index, uint row, tfx_ribbon_vertex_row vertex) {
	tfx_ribbon_vertex_buffers[buffer_index][row] = vertex;
}

TFX_BINDLESS_ACCESS void tfx_store_ribbon_triangle(uint buffer_index, uint row, uint3 triangle) {
	tfx_ribbon_index_buffers[buffer_index][row] = triangle.x;
	tfx_ribbon_index_buffers[buffer_index][row + 1] = triangle.y;
	tfx_ribbon_index_buffers[buffer_index][row + 2] = triangle.z;
}

TFX_BINDLESS_ACCESS void tfx_store_ribbon_index4(uint buffer_index, uint row, uint4 indices) {
	tfx_ribbon_index_buffers[buffer_index][row] = indices.x;
	tfx_ribbon_index_buffers[buffer_index][row + 1] = indices.y;
	tfx_ribbon_index_buffers[buffer_index][row + 2] = indices.z;
	tfx_ribbon_index_buffers[buffer_index][row + 3] = indices.w;
}

TFX_BINDLESS_ACCESS uint tfx_load_offset(uint buffer_index, uint row) {
	return tfx_offset_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS tfx_animation_instance tfx_load_animation_instance(uint buffer_index, uint row) {
	return tfx_animation_instance_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS tfx_ribbon_instance_data tfx_load_baked_ribbon(uint buffer_index, uint row) {
	return tfx_baked_ribbon_buffers[buffer_index][row];
}

TFX_BINDLESS_ACCESS tfx_animation_ribbon_properties tfx_load_ribbon_properties(uint buffer_index, uint row) {
	return tfx_ribbon_properties_buffers[buffer_index][row];
}

//Every shape has its own image, so the index varies per particle rather than per draw and the descriptor read is non uniform
TFX_BINDLESS_ACCESS float4 tfx_sample_particle_image(uint image_index, uint sampler_index, float3 tex_coord) {
	return tfx_images[NonUniformResourceIndex(image_index)].Sample(tfx_samplers[sampler_index], tex_coord);
}

TFX_BINDLESS_ACCESS float4 tfx_load_color_ramp(uint texture_index, int3 texel) {
	return tfx_images[texture_index].Load(int4(texel, 0));
}

tfx_billboard_push tfx_billboard_entry_push() {
	return tfx_billboard_push_constants;
}

tfx_baked_billboard_push tfx_baked_billboard_entry_push() {
	return tfx_baked_billboard_push_constants;
}
#endif

//The ribbon emitter up to alpha_threshold, as laid out in the row. Bindless reads it field by field, the fixed bindings in one 92 byte load
struct tfx_ribbon_emitter_frame {
	uint2 quaternion;
	uint lookup_offset;
	uint angle_type;
	float3 position;
	float age;
	float3 captured_position;
	uint morph_segment_start_index;
	float noise_frequency;
	float noise_speed;
	float noise_phase_range;
	float noise_lock_rate;
	float3 fixed_angle_normal;
	uint sample_count_noise;
	uint start_frame_index;
	float lag_time;
	uint lag_block;
};

//Bytes 96..127 of tfx_ribbon_emitter, only loaded when tfx_ribbon_stretched is set
struct tfx_ribbon_endpoint_frame {
	float3 path_origin;
	uint chord_axis;
	float effect_scale;
	float axial_scale;
	float captured_axial_scale;
	uint endpoint_mode;
};

#if defined(TFX_FIXED_BINDINGS)
tfx_ribbon_emitter_frame tfx_load_ribbon_emitter_frame(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_emitters.Load<tfx_ribbon_emitter_frame>(row * tfx_ribbon_emitter_row_bytes);
}

tfx_ribbon_endpoint_frame tfx_load_ribbon_endpoint_frame(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_emitters.Load<tfx_ribbon_endpoint_frame>(row * tfx_ribbon_emitter_row_bytes + tfx_ribbon_endpoint_offset);
}

//What the ribbon vertex shader needs of the emitter: .x = lookup_offset, .y = start_frame_index, .z = alpha_threshold as uint bits
uint3 tfx_load_ribbon_emitter_draw(uint buffer_index, uint row) {
	const tfx_ribbon_emitter_frame emitter = tfx_load_ribbon_emitter_frame(buffer_index, row);
	return uint3(emitter.lookup_offset, emitter.start_frame_index, tfx_fixed_ribbon_emitters.Load<uint>(row * tfx_ribbon_emitter_row_bytes + tfx_ribbon_alpha_threshold_offset));
}

//The emitter's lighting word, which sits above the angle type
uint tfx_load_ribbon_emitter_lighting(uint buffer_index, uint row) {
	return tfx_fixed_ribbon_emitters.Load<uint>(row * tfx_ribbon_emitter_row_bytes + tfx_ribbon_angle_type_offset) >> 8;
}
#else
TFX_BINDLESS_ACCESS tfx_ribbon_emitter_frame tfx_load_ribbon_emitter_frame(uint buffer_index, uint row) {
	tfx_ribbon_emitter_frame frame;
	frame.quaternion = TFX_RIBBON_EMITTER_ROW(buffer_index, row).quaternion;
	frame.lookup_offset = TFX_RIBBON_EMITTER_ROW(buffer_index, row).lookup_offset;
	frame.angle_type = TFX_RIBBON_EMITTER_ROW(buffer_index, row).angle_type;
	frame.position = TFX_RIBBON_EMITTER_ROW(buffer_index, row).position;
	frame.age = TFX_RIBBON_EMITTER_ROW(buffer_index, row).age;
	frame.captured_position = TFX_RIBBON_EMITTER_ROW(buffer_index, row).captured_position;
	frame.morph_segment_start_index = TFX_RIBBON_EMITTER_ROW(buffer_index, row).morph_segment_start_index;
	frame.noise_frequency = TFX_RIBBON_EMITTER_ROW(buffer_index, row).noise_frequency;
	frame.noise_speed = TFX_RIBBON_EMITTER_ROW(buffer_index, row).noise_speed;
	frame.noise_phase_range = TFX_RIBBON_EMITTER_ROW(buffer_index, row).noise_phase_range;
	frame.noise_lock_rate = TFX_RIBBON_EMITTER_ROW(buffer_index, row).noise_lock_rate;
	frame.fixed_angle_normal = TFX_RIBBON_EMITTER_ROW(buffer_index, row).fixed_angle_normal;
	frame.sample_count_noise = TFX_RIBBON_EMITTER_ROW(buffer_index, row).sample_count_noise;
	frame.start_frame_index = TFX_RIBBON_EMITTER_ROW(buffer_index, row).start_frame_index;
	frame.lag_time = TFX_RIBBON_EMITTER_ROW(buffer_index, row).lag_time;
	frame.lag_block = TFX_RIBBON_EMITTER_ROW(buffer_index, row).lag_block;
	return frame;
}

TFX_BINDLESS_ACCESS tfx_ribbon_endpoint_frame tfx_load_ribbon_endpoint_frame(uint buffer_index, uint row) {
	tfx_ribbon_endpoint_frame frame;
	frame.path_origin = TFX_RIBBON_EMITTER_ROW(buffer_index, row).path_origin;
	frame.chord_axis = TFX_RIBBON_EMITTER_ROW(buffer_index, row).chord_axis;
	frame.effect_scale = TFX_RIBBON_EMITTER_ROW(buffer_index, row).effect_scale;
	frame.axial_scale = TFX_RIBBON_EMITTER_ROW(buffer_index, row).axial_scale;
	frame.captured_axial_scale = TFX_RIBBON_EMITTER_ROW(buffer_index, row).captured_axial_scale;
	frame.endpoint_mode = TFX_RIBBON_EMITTER_ROW(buffer_index, row).endpoint_mode;
	return frame;
}

//What the ribbon vertex shader needs of the emitter: .x = lookup_offset, .y = start_frame_index, .z = alpha_threshold as uint bits
TFX_BINDLESS_ACCESS uint3 tfx_load_ribbon_emitter_draw(uint buffer_index, uint row) {
	return uint3(TFX_RIBBON_EMITTER_ROW(buffer_index, row).lookup_offset, TFX_RIBBON_EMITTER_ROW(buffer_index, row).start_frame_index,
	             asuint(TFX_RIBBON_EMITTER_ROW(buffer_index, row).alpha_threshold));
}

//The emitter's lighting word, which sits above the angle type
TFX_BINDLESS_ACCESS uint tfx_load_ribbon_emitter_lighting(uint buffer_index, uint row) {
	return TFX_RIBBON_EMITTER_ROW(buffer_index, row).angle_type >> 8;
}
#endif

//The bounds passes are editor only, so they have no fixed binding
TFX_BINDLESS_ACCESS void tfx_store_bounding_box(uint buffer_index, uint row, tfx_bounding_box box) {
	tfx_bounding_box_buffers[buffer_index][row] = box;
}

//--- Billboard_draw

//tfx_instance_t through the pipeline's vertex formats, one per instance. Fixed bindings pull instances from a storage buffer
//instead of vertex attributes, so they drop the locations and semantics (or Slang's WGSL puts @location(0) on every field)
struct tfx_billboard_input {
#if defined(TFX_FIXED_BINDINGS)
	float4 position;						//Stretch in w
	float4 quaternion;						//r16g16b16a16_snorm
	int2 size;								//r16g16_sint, because D3D, Metal and WebGPU have no sscaled formats
	float4 alignment_hue;					//r8g8b8a8_snorm, the alignment in xyz and the hue in w, where 1 is 180 degrees
	int2 intensity_gradient_map;			//r16g16_sint
	float4 curved_alpha_life;				//r8g8b8a8_unorm, w is 1 - opacity on live instances (0 is full opacity)
	uint indexes;							//[gpu property index << 16 | capture flag << 15 | image frame in the low 13 bits]
	uint captured_index;
#else
	[[vk::location(0)]] float4 position : POSITION;							//Stretch in w
	[[vk::location(1)]] float4 quaternion : QUATERNION;						//r16g16b16a16_snorm
	[[vk::location(2)]] int2 size : SIZE;									//r16g16_sint, because D3D, Metal and WebGPU have no sscaled formats
	[[vk::location(3)]] float4 alignment_hue : ALIGNMENT;					//r8g8b8a8_snorm, the alignment in xyz and the hue in w, where 1 is 180 degrees
	[[vk::location(4)]] int2 intensity_gradient_map : INTENSITY;			//r16g16_sint
	[[vk::location(5)]] float4 curved_alpha_life : CURVED_ALPHA;			//r8g8b8a8_unorm, w is 1 - opacity on live instances (0 is full opacity)
	[[vk::location(6)]] uint indexes : INDEXES;								//[gpu property index << 16 | capture flag << 15 | image frame in the low 13 bits]
	[[vk::location(7)]] uint captured_index : CAPTURED_INDEX;
#endif
};

//Explicit locations, so the editor's GLSL fragment shaders can take the same varyings. Only the uv is interpolated, the rest is per instance
struct tfx_billboard_output {
	float4 position : SV_Position;
	[[vk::location(0)]] float2 uv : TEXCOORD0;
	[[vk::location(1)]] nointerpolation uint2 indexes : TEXCOORD1;						//.x = [bindless image << 16 | image layer], .y = [(1 - fade) unorm8 << 24 | alpha threshold unorm8 << 16 | color ramp layer << 8 | color ramp row]
	[[vk::location(2)]] nointerpolation float4 intensity_curved_alpha_map : TEXCOORD2;	//Intensity, curved alpha, sharpness, gradient map
	[[vk::location(3)]] nointerpolation float2 hue_coefficients : TEXCOORD3;			//tfx_hue_coefficients
};

//tfx_billboard_output with the quad's world space axes, the normal turned towards the camera
struct tfx_lit_billboard_output {
	float4 position : SV_Position;
	[[vk::location(0)]] float2 uv : TEXCOORD0;
	[[vk::location(1)]] nointerpolation uint2 indexes : TEXCOORD1;
	[[vk::location(2)]] nointerpolation float4 intensity_curved_alpha_map : TEXCOORD2;
	[[vk::location(3)]] float2 quad : TEXCOORD3;										//-1 to 1 across the quad, +y up, for the roundness
	[[vk::location(4)]] nointerpolation float3 tangent : TEXCOORD4;
	[[vk::location(5)]] nointerpolation float3 bitangent : TEXCOORD5;
	[[vk::location(6)]] nointerpolation float3 normal : TEXCOORD6;
	[[vk::location(7)]] nointerpolation uint lighting : TEXCOORD7;						//The emitter's [wrap << 16 | roundness << 8]
	[[vk::location(8)]] nointerpolation float2 hue_coefficients : TEXCOORD8;
};

//Plain copy of tfx_billboard_output without I/O attributes, so lit vertex shaders never emit tfx_billboard_output as a non-IO WGSL struct
struct tfx_billboard_vertex_data {
	float4 position;
	float2 uv;
	uint2 indexes;
	float4 intensity_curved_alpha_map;
	float2 hue_coefficients;
};

//What the lit vertex shaders need of a billboard draw besides its outputs
struct tfx_billboard_placement {
	float3x3 rotation;
	float3x3 view_rotation;
	float3 view_centre;
	bool world_oriented;				//Alignments 1 and 3, where the quad's axes are in world space, not view space
	uint lighting;
};

tfx_billboard_output tfx_pack_billboard_output(tfx_billboard_vertex_data data) {
	tfx_billboard_output output;
	output.position = data.position;
	output.uv = data.uv;
	output.indexes = data.indexes;
	output.intensity_curved_alpha_map = data.intensity_curved_alpha_map;
	output.hue_coefficients = data.hue_coefficients;
	return output;
}

//Everything but the position, which the live and baked billboards share
tfx_billboard_vertex_data tfx_billboard_varyings_data(float4 clip_position, uint corner, tfx_image_data image, tfx_emitter_properties properties, float2 intensity_gradient_map, float3 curved_alpha_life, float hue, float fade) {
	tfx_billboard_vertex_data output;
	output.position = clip_position;
	output.uv = float2((corner & 1u) != 0 ? image.uv.z : image.uv.x, (corner >> 1) != 0 ? image.uv.w : image.uv.y);
	const uint inv_fade = uint(saturate(1.0 - fade) * 255.0 + 0.5);
	output.indexes = uint2(image.texture_array_index, (properties.color_ramp_indexes & 0xFFFFu) | (uint(saturate(properties.alpha_threshold) * 255.0 + 0.5) << 16) | (inv_fade << 24));
	output.intensity_curved_alpha_map = float4(intensity_gradient_map.x * tfx_color_unpack_scale, curved_alpha_life.x, curved_alpha_life.y, intensity_gradient_map.y * tfx_color_unpack_scale);
	output.hue_coefficients = tfx_hue_coefficients(hue * 3.14159265, output.intensity_curved_alpha_map.x);
	return output;
}

tfx_billboard_output tfx_billboard_varyings(float4 clip_position, uint corner, tfx_image_data image, tfx_emitter_properties properties, float2 intensity_gradient_map, float3 curved_alpha_life, float hue, float fade) {
	return tfx_pack_billboard_output(tfx_billboard_varyings_data(clip_position, corner, image, properties, intensity_gradient_map, curved_alpha_life, hue, fade));
}

float tfx_camera_fade(uint property_flags, float3 view_position) {
	const uint distance_half = property_flags >> 16;
	if (distance_half == 0u) {
		return 1.0;
	}
	const float fade_outer = tfx_half_to_float(distance_half);
	const float fade_inner = fade_outer * (float((property_flags >> 8) & 0xFFu) * (1.0 / 255.0));
	const float camera_distance = length(view_position);
	if (fade_outer <= fade_inner) {
		return step(fade_outer, camera_distance);
	}
	return smoothstep(fade_inner, fade_outer, camera_distance);
}

//The live billboard draw. Each instance is interpolated from its captured self in the previous buffer by the uniform buffer's timer_lerp
tfx_billboard_vertex_data tfx_live_billboard_data(tfx_billboard_push push, tfx_billboard_input input, uint corner, out tfx_billboard_placement placement) {
	const tfx_view_uniforms camera = tfx_load_view(push.uniform_index);
	const tfx_emitter_properties properties = tfx_load_emitter_properties(push.properties_index, (input.indexes >> 16) & 0xFFFFu);

	const float2 size = float2(input.size) * tfx_size_unpack_scale;
	const float4 quaternion = normalize(input.quaternion);

	//Not interpolated on a particle's first frame, when it loops back to the start of a path, or when too long has passed, and hidden that frame
	const float interpolate_is_active = float((input.indexes & tfx_capture_bit) >> 15);
	//The captured index means nothing without the capture bit, so row 0 keeps that read in range
	const uint previous_index = interpolate_is_active > 0.0 ? (input.captured_index & 0x0FFFFFFFu) + push.index_offset : 0;
	const tfx_instance previous = tfx_load_instance_row(push.prev_billboards_index, previous_index);

	const float2 lerped_size = lerp(tfx_unpack_sscaled16x2(previous.size) * tfx_size_unpack_scale, size, camera.timer_lerp) * interpolate_is_active;
	const float3 lerped_position = lerp(previous.position.xyz, input.position.xyz, camera.timer_lerp);
	float4 previous_quaternion = tfx_unpack16bit_quaternion(previous.quaternion);
	//q and -q are the same rotation, and lerping from one to the other passes through zero
	previous_quaternion = dot(previous_quaternion, quaternion) < 0.0 ? -previous_quaternion : previous_quaternion;
	const float4 lerped_quaternion = normalize(lerp(previous_quaternion, quaternion, camera.timer_lerp));
	float3 motion = input.position.xyz - previous.position.xyz;
	motion.z += 0.000001;

	const bool has_alignment = dot(input.alignment_hue.xyz, input.alignment_hue.xyz) > 0;
	const float travel_distance = length(motion);
	const float stretch_factor = input.position.w * interpolate_is_active;
	motion = normalize(motion);
	const float3 final_alignment = has_alignment ? input.alignment_hue.xyz : motion;

	const uint align_flags = (properties.flags & tfx_prealigned_vector_flag) != 0u ? 0x1u : (properties.flags & 0x3u);
	const bool billboarding = (align_flags & 0x1u) != 0;

	//GLSL's v * inverse(mat3(view)), which is the view rotation times v because a look at view is orthonormal
	const float3x3 view_rotation = tfx_view_rotation(camera.view);
	const float3x3 rotation = tfx_billboard_rotation(lerped_quaternion, final_alignment, mul(view_rotation, final_alignment), align_flags);

	float3 position = mul(rotation, tfx_billboard_corner(corner, lerped_size, properties.image_handle));

	//Stretch follows the direction of travel, and a stretch of 1 is the distance travelled in a 60th of a second (position.w has the update length taken out).
	//Each corner moves along it by its own projection over the quad's projected half extent, which keeps the silhouette continuous as
	//the direction sweeps past a corner where sign(dot) would snap, and keeps the total elongation at travel_distance
	const float3 stretch_direction = billboarding ? motion : normalize(mul(view_rotation, motion));
	float projected_half_extent = 0.0;
	for (uint quad_corner = 0; quad_corner < 4; ++quad_corner) {
		projected_half_extent = max(projected_half_extent, abs(dot(mul(rotation, tfx_billboard_corner(quad_corner, lerped_size, properties.image_handle)), stretch_direction)));
	}
	const float3 stretch_offset = stretch_direction * (dot(position, stretch_direction) / max(projected_half_extent, 0.00001)) * 0.5 * travel_distance * stretch_factor;
	position += (travel_distance > 0.00001 && stretch_factor > 0.0) ? stretch_offset : float3(0.0, 0.0, 0.0);

	//A camera facing quad's corners are offsets in view space, the rest are rotated by the view with the centre
	const float4 view_position = mul(camera.view, float4(lerped_position, 1.0));
	const float fade = (1.0 - lerp(tfx_unpack_unorm8x4(previous.curved_alpha_life).w, input.curved_alpha_life.w, camera.timer_lerp)) * tfx_camera_fade(properties.flags, view_position.xyz);
	const float3 view_offset = fade > 0.0 ? (billboarding ? mul(view_rotation, position) : position) : float3(0.0, 0.0, 0.0);
	const float4 clip_position = mul(camera.projection, float4(view_position.xyz + view_offset, view_position.w));

	placement.rotation = rotation;
	placement.view_rotation = view_rotation;
	placement.view_centre = view_position.xyz;
	placement.world_oriented = billboarding;
	placement.lighting = properties.lighting;

	//The sprite holds the animation frame only, the emitter's properties hold where its image starts
	const tfx_image_data image = tfx_load_image_data(push.image_data_index, properties.start_frame_index + (input.indexes & 0x00001FFFu));
	return tfx_billboard_varyings_data(clip_position, corner, image, properties, float2(input.intensity_gradient_map), input.curved_alpha_life.xyz, input.alignment_hue.w, fade);
}

tfx_billboard_output tfx_live_billboard(tfx_billboard_push push, tfx_billboard_input input, uint corner, out tfx_billboard_placement placement) {
	return tfx_pack_billboard_output(tfx_live_billboard_data(push, input, corner, placement));
}

tfx_billboard_output tfx_live_billboard(tfx_billboard_push push, tfx_billboard_input input, uint corner) {
	tfx_billboard_placement placement;
	return tfx_pack_billboard_output(tfx_live_billboard_data(push, input, corner, placement));
}

#if defined(TFX_FIXED_BINDINGS)
//What the vertex formats do to tfx_instance_t, for the fixed bindings, which read the instance from a buffer
tfx_billboard_input tfx_unpack_billboard_input(tfx_instance instance) {
	tfx_billboard_input input;
	input.position = instance.position;
	input.quaternion = max(tfx_unpack16bit_quaternion(instance.quaternion), -1.0);
	input.size = tfx_unpack_sint16x2(instance.size);
	input.alignment_hue = tfx_unpack_snorm8x4(instance.alignment);
	input.intensity_gradient_map = tfx_unpack_sint16x2(instance.intensity_gradient_map);
	input.curved_alpha_life = tfx_unpack_unorm8x4(instance.curved_alpha_life);
	input.indexes = instance.indexes;
	input.captured_index = instance.captured_index;
	return input;
}
#endif

//The baked billboard draw. tfx_sprite_playback has already interpolated, resolved the image frame with its start frame, and baked
//the stretch into position.w, so nothing here reads a previous buffer
tfx_billboard_vertex_data tfx_baked_billboard_data(tfx_baked_billboard_push push, tfx_billboard_input input, uint corner, out tfx_billboard_placement placement) {
	const tfx_view_uniforms camera = tfx_load_view(push.uniform_index);
	const tfx_emitter_properties properties = tfx_load_emitter_properties(push.properties_index, (input.indexes >> 16) & 0xFFFFu);

	const uint align_flags = (properties.flags & tfx_prealigned_vector_flag) != 0u ? 0x1u : (properties.flags & 0x3u);
	const bool billboarding = (align_flags & 0x1u) != 0;
	const float3x3 view_rotation = tfx_view_rotation(camera.view);
	const float3 alignment = input.alignment_hue.xyz;
	const float3 camera_relative_alignment = mul(view_rotation, alignment);
	const float3x3 rotation = tfx_billboard_rotation(normalize(input.quaternion), alignment, camera_relative_alignment, align_flags);

	float3 position = mul(rotation, tfx_billboard_corner(corner, float2(input.size) * tfx_size_unpack_scale, properties.image_handle));

	//position.w is the baked stretch, half of it forwards along the alignment and half backwards
	const float3 stretch_direction = billboarding ? alignment : normalize(camera_relative_alignment);
	position += input.position.w > 0.00001 ? stretch_direction * sign(dot(position, stretch_direction)) * 0.5 * input.position.w : float3(0.0, 0.0, 0.0);

	const float4 view_position = mul(camera.view, float4(input.position.xyz, 1.0));
	const float fade = (1.0 - input.curved_alpha_life.w) * tfx_camera_fade(properties.flags, view_position.xyz);
	const float3 view_offset = fade > 0.0 ? (billboarding ? mul(view_rotation, position) : position) : float3(0.0, 0.0, 0.0);
	float4 clip_position = mul(camera.projection, float4(view_position.xyz + view_offset, view_position.w));
	clip_position.xy += float2(push.ndc_offset_x, push.ndc_offset_y) * clip_position.w;

	placement.rotation = rotation;
	placement.view_rotation = view_rotation;
	placement.view_centre = view_position.xyz;
	placement.world_oriented = billboarding;
	placement.lighting = properties.lighting;

	const tfx_image_data image = tfx_load_image_data(push.image_data_index, input.indexes & 0x00001FFFu);
	return tfx_billboard_varyings_data(clip_position, corner, image, properties, float2(input.intensity_gradient_map), input.curved_alpha_life.xyz, input.alignment_hue.w, fade);
}

tfx_billboard_output tfx_baked_billboard(tfx_baked_billboard_push push, tfx_billboard_input input, uint corner, out tfx_billboard_placement placement) {
	return tfx_pack_billboard_output(tfx_baked_billboard_data(push, input, corner, placement));
}

tfx_billboard_output tfx_baked_billboard(tfx_baked_billboard_push push, tfx_billboard_input input, uint corner) {
	tfx_billboard_placement placement;
	return tfx_pack_billboard_output(tfx_baked_billboard_data(push, input, corner, placement));
}

tfx_lit_billboard_output tfx_lit_billboard(tfx_billboard_vertex_data output, uint corner, tfx_billboard_placement placement) {
	tfx_lit_billboard_output lit;
	lit.position = output.position;
	lit.uv = output.uv;
	lit.indexes = output.indexes;
	lit.intensity_curved_alpha_map = output.intensity_curved_alpha_map;
	lit.hue_coefficients = output.hue_coefficients;
	lit.quad = float2(float(corner & 1u) * 2.0 - 1.0, 1.0 - float(corner >> 1) * 2.0);
	lit.lighting = placement.lighting;

	const float3 tangent = mul(placement.rotation, float3(1.0, 0.0, 0.0));
	const float3 bitangent = mul(placement.rotation, float3(0.0, 1.0, 0.0));
	const float3 normal = mul(placement.rotation, float3(0.0, 0.0, 1.0));
	const float3 view_normal = placement.world_oriented ? mul(placement.view_rotation, normal) : normal;
	//The quad's back faces the camera when its normal points the same way as the centre does from the camera
	const float facing = dot(view_normal, placement.view_centre) > 0.0 ? -1.0 : 1.0;
	//Alignments 0 and 2 build the quad in view space, and the view rotation's transpose takes it back to the world
	lit.tangent = placement.world_oriented ? tangent : mul(tangent, placement.view_rotation);
	lit.bitangent = placement.world_oriented ? bitangent : mul(bitangent, placement.view_rotation);
	lit.normal = (placement.world_oriented ? normal : mul(normal, placement.view_rotation)) * facing;
	return lit;
}

//--- Ribbon_shape

//The ribbon graphs, noise and path sampling that the ribbon build and the ribbon bounds share

//Graph slots in an emitter's block of the ribbon graph lookups
static const uint tfx_ribbon_graph_intensity = 0;
static const uint tfx_ribbon_graph_alpha_sharpness = 1;
static const uint tfx_ribbon_graph_curved_alpha = 2;
static const uint tfx_ribbon_graph_gradient_map = 3;
static const uint tfx_ribbon_graph_width = 4;
static const uint tfx_ribbon_graph_scale = 5;
static const uint tfx_ribbon_graph_uv_offset_y = 6;
static const uint tfx_ribbon_graph_uv_scale_y = 7;
static const uint tfx_ribbon_graph_clip_offset = 8;
static const uint tfx_ribbon_graph_clip_size = 9;
static const uint tfx_ribbon_graph_morph_amount = 10;
static const uint tfx_ribbon_graph_noise_amount = 11;
static const uint tfx_ribbon_graph_noise_scroll = 12;
static const uint tfx_ribbon_graph_lag_amount = 13;
static const uint tfx_ribbon_graph_intensity_overlength = 14;
static const uint tfx_ribbon_graph_alpha_sharpness_overlength = 15;
static const uint tfx_ribbon_graph_curved_alpha_overlength = 16;
static const uint tfx_ribbon_graph_gradient_map_overlength = 17;
static const uint tfx_ribbon_graph_width_overlength = 18;
static const uint tfx_ribbon_graph_fixed_angle = 19;
static const uint tfx_ribbon_graph_morph_bias = 20;
static const uint tfx_ribbon_graph_noise_envelope = 21;
static const uint tfx_ribbon_graph_lag_profile = 22;
//23 is the ribbon's hue overtime, which the CPU samples into tfx_ribbon::scale
static const uint tfx_ribbon_graph_hue_overlength = 24;

//tfx_ribbon_flag_bits
static const uint tfx_ribbon_active = 1 << 0;
static const uint tfx_ribbon_relative = 1 << 1;
static const uint tfx_ribbon_random_morph = 1 << 2;
static const uint tfx_ribbon_stretched = 1 << 3;
static const uint tfx_ribbon_flags_shift = 24;
static const uint tfx_ribbon_start_index_mask = 0x00FFFFFFu;

//Hash axes of the ribbon noise phase offset, one per field axis. They must differ from each other and from every other axis, or the offsets correlate
static const uint tfx_ribbon_noise_phase_x_axis = 0x27d4eb2du;
static const uint tfx_ribbon_noise_phase_y_axis = 0x165667b1u;
static const uint tfx_ribbon_noise_phase_z_axis = 0x9e3779b1u;
static const uint tfx_ribbon_random_morph_axis = 0x85ebca77u;

//The noise algorithm in the low 4 bits of a ribbon's packed noise, the octaves in the next 4
static const uint tfx_ribbon_noise_value = 4u;

float tfx_ribbon_emitter_graph(uint graphs_index, uint lookup_offset, uint slot, float t) {
	return tfx_sample_graph(tfx_load_graph_row(graphs_index, lookup_offset + slot), t);
}

//Perlin's gradient select: one of the cube's edge vectors, picked by the low bits of the hash
float tfx_gradient_dot(uint hash, float3 distance_to_corner) {
	const uint h = hash & 15u;
	const float u = h < 8u ? distance_to_corner.x : distance_to_corner.y;
	const float v = h < 4u ? distance_to_corner.y : ((h == 12u || h == 14u) ? distance_to_corner.x : distance_to_corner.z);
	return ((h & 1u) == 0u ? u : -u) + ((h & 2u) == 0u ? v : -v);
}

static const int3 tfx_noise_primes = int3(1619, 31337, 6971);

//One scalar field of gradient noise. The lattice holds zero and the gradient is what's random, so the field crosses a cell boundary
//with a non zero slope. Value noise stalls at every boundary to stay continuous, which reads as morphing between fixed poses
float tfx_gradient_noise_field(float3 position, uint seed) {
	const float3 floor_position = floor(position);
	const float3 relative = position - floor_position;
	//Quintic fade: zero first and second derivative at the boundary, so the gradient stays continuous
	const float3 fade = relative * relative * relative * (relative * (relative * 6.0 - 15.0) + 10.0);

	const int3 lattice0 = int3(floor_position) * tfx_noise_primes;
	const int3 lattice1 = lattice0 + tfx_noise_primes;

	const float near_lower = lerp(tfx_gradient_dot(tfx_seedgen(uint(lattice0.x + lattice0.y) ^ uint(lattice0.z) ^ seed), relative),
	                              tfx_gradient_dot(tfx_seedgen(uint(lattice1.x + lattice0.y) ^ uint(lattice0.z) ^ seed), relative - float3(1.0, 0.0, 0.0)), fade.x);
	const float far_lower = lerp(tfx_gradient_dot(tfx_seedgen(uint(lattice0.x + lattice1.y) ^ uint(lattice0.z) ^ seed), relative - float3(0.0, 1.0, 0.0)),
	                             tfx_gradient_dot(tfx_seedgen(uint(lattice1.x + lattice1.y) ^ uint(lattice0.z) ^ seed), relative - float3(1.0, 1.0, 0.0)), fade.x);
	const float lower_slice = lerp(near_lower, far_lower, fade.y);

	const float near_upper = lerp(tfx_gradient_dot(tfx_seedgen(uint(lattice0.x + lattice0.y) ^ uint(lattice1.z) ^ seed), relative - float3(0.0, 0.0, 1.0)),
	                              tfx_gradient_dot(tfx_seedgen(uint(lattice1.x + lattice0.y) ^ uint(lattice1.z) ^ seed), relative - float3(1.0, 0.0, 1.0)), fade.x);
	const float far_upper = lerp(tfx_gradient_dot(tfx_seedgen(uint(lattice0.x + lattice1.y) ^ uint(lattice1.z) ^ seed), relative - float3(0.0, 1.0, 1.0)),
	                             tfx_gradient_dot(tfx_seedgen(uint(lattice1.x + lattice1.y) ^ uint(lattice1.z) ^ seed), relative - float3(1.0, 1.0, 1.0)), fade.x);
	const float upper_slice = lerp(near_upper, far_upper, fade.y);

	return lerp(lower_slice, upper_slice, fade.z);
}

//Measured so gradient noise lands at the value noise's rms, otherwise switching algorithm would read as an amplitude change
static const float tfx_gradient_noise_scale = 1.397;

//Three decorrelated fields, three times the work of value noise, which gets all three axes out of one hash
float3 tfx_gradient_noise_3d(float3 position) {
	return float3(tfx_gradient_noise_field(position, 0u),
	              tfx_gradient_noise_field(position, 0x9e3779b9u),
	              tfx_gradient_noise_field(position, 0x85ebca6bu)) * tfx_gradient_noise_scale;
}

//Octaves at doubling frequency and halving amplitude, normalised by the root of the summed squares: independent octaves add in
//variance, so that keeps the apparent amplitude constant as the octave count changes
float3 tfx_ribbon_noise_octaves(float3 position, uint algorithm, uint octaves) {
	float3 sum = float3(0.0, 0.0, 0.0);
	float amplitude = 1.0;
	float frequency = 1.0;
	float normalisation = 0.0;
	for (uint octave = 0u; octave < octaves; ++octave) {
		sum += amplitude * (algorithm == tfx_ribbon_noise_value ? tfx_value_noise_3d(position * frequency) : tfx_gradient_noise_3d(position * frequency));
		normalisation += amplitude * amplitude;
		amplitude *= 0.5;
		frequency *= 2.0;
	}
	return sum * rsqrt(max(normalisation, 1e-8));
}

//Where along the noise field a ribbon samples: its own phase offset, scrolled by the scroll graph and moved through time
float3 tfx_ribbon_noise_sample_offset(float age, uint phase_seed, float phase_range, float noise_speed, float noise_lock_rate, float noise_scroll) {
	float noise_time = age * noise_speed;
	if (noise_lock_rate > 0.0) {
		noise_time = floor(noise_time * noise_lock_rate) / noise_lock_rate;
	}
	const float3 phase_offset = float3(tfx_white_unit(phase_seed, tfx_ribbon_noise_phase_x_axis),
	                                   tfx_white_unit(phase_seed, tfx_ribbon_noise_phase_y_axis),
	                                   tfx_white_unit(phase_seed, tfx_ribbon_noise_phase_z_axis)) * phase_range;
	return phase_offset + float3(noise_scroll, noise_time, 0.0);
}

//With a clip size only the clip window from the clip offset is sampled, and all of the ribbon's segments are squeezed into it
float tfx_ribbon_path_sample_fraction(int segment, uint segment_count, uint sample_count, float clip_offset, float clip_size, out uint first_sample) {
	const float segment_lerp = float(segment) / float(segment_count - 1);
	const float stored = clamp(clip_offset + segment_lerp * clip_size, 0.0, 1.0) * float(sample_count - 1);
	first_sample = min(uint(stored), sample_count - 2);
	return clamp(stored - float(first_sample), 0.0, 1.0);
}

float3 tfx_sample_ribbon_path(uint segments_index, int segment, uint segment_count, uint base_index, uint sample_count, float clip_offset, float clip_size) {
	uint first_sample;
	const float fraction = tfx_ribbon_path_sample_fraction(segment, segment_count, sample_count, clip_offset, clip_size, first_sample);
	return lerp(tfx_load_ribbon_segment(segments_index, base_index + first_sample), tfx_load_ribbon_segment(segments_index, base_index + first_sample + 1), fraction);
}

//Path, then morph, then noise. Both paths are stored at the same density, so one sample pair addresses either. The bias is looked up
//per segment rather than reused from the centre one, otherwise a steep bias flattens the forward vector across the transition band
float3 tfx_sample_ribbon_shape(uint segments_index, int segment, uint segment_count, uint base_index, uint morph_base_index, uint sample_count,
                               float clip_offset, float clip_size, float morph_amount, tfx_gpu_graph_data morph_bias_graph, tfx_gpu_graph_data noise_envelope_graph,
                               float noise_amplitude, float noise_frequency, float3 noise_sample_offset, uint noise_packed) {
	float3 position = tfx_sample_ribbon_path(segments_index, segment, segment_count, base_index, sample_count, clip_offset, clip_size);
	const float segment_lerp = float(segment) / float(segment_count - 1);
	if (morph_base_index != tfx_invalid_index) {
		const float morph = clamp(morph_amount + tfx_sample_graph(morph_bias_graph, clamp(segment_lerp, 0.0, 1.0)), 0.0, 1.0);
		position = lerp(position, tfx_sample_ribbon_path(segments_index, segment, segment_count, morph_base_index, sample_count, clip_offset, clip_size), morph);
	}
	if (noise_amplitude == 0.0 || noise_packed == 0u) {
		return position;
	}
	const float envelope = tfx_sample_graph(noise_envelope_graph, clamp(segment_lerp, 0.0, 1.0));
	const float3 sample_position = noise_sample_offset + float3(segment_lerp * noise_frequency, 0.0, 0.0);
	return position + noise_amplitude * envelope * tfx_ribbon_noise_octaves(sample_position, noise_packed & 0xFu, (noise_packed >> 4) & 0xFu);
}

//--- Ribbon_draw

//tfx_ribbon_vertex_t through the pipeline's vertex formats. Fixed bindings pull vertexes from a storage buffer
//instead of vertex attributes, so they drop the locations and semantics (or Slang's WGSL puts @location(0) on every field)
struct tfx_ribbon_input {
#if defined(TFX_FIXED_BINDINGS)
	float3 position;
	uint segment_index;
	float2 uv_offset_scale;
	uint ribbon_index;
#else
	[[vk::location(0)]] float3 position : POSITION;
	[[vk::location(1)]] uint segment_index : SEGMENT_INDEX;
	[[vk::location(2)]] float2 uv_offset_scale : UV_OFFSET_SCALE;
	[[vk::location(3)]] uint ribbon_index : RIBBON_INDEX;
#endif
};

struct tfx_ribbon_output {
	float4 position : SV_Position;
	[[vk::location(0)]] float3 tex_coord : TEXCOORD0;
	[[vk::location(1)]] nointerpolation int3 texture_indexes : TEXCOORD1;
	[[vk::location(2)]] float4 intensity_curved_alpha_map : TEXCOORD2;
	//The fixed bindings sample one atlas, so there the fragment shader has no use for it
#if !defined(TFX_FIXED_BINDINGS)
	[[vk::location(3)]] nointerpolation uint image_index : TEXCOORD3;
#endif
	//0 to 1 across the ribbon's width, so its screen space derivative gives the ribbon's width in pixels
	[[vk::location(4)]] float ribbon_across : TEXCOORD4;
	[[vk::location(5)]] float2 hue_coefficients : TEXCOORD5;							//tfx_hue_coefficients
};

struct tfx_lit_ribbon_output {
	float4 position : SV_Position;
	[[vk::location(0)]] float3 tex_coord : TEXCOORD0;
	[[vk::location(1)]] nointerpolation int3 texture_indexes : TEXCOORD1;
	[[vk::location(2)]] float4 intensity_curved_alpha_map : TEXCOORD2;
#if !defined(TFX_FIXED_BINDINGS)
	[[vk::location(3)]] nointerpolation uint image_index : TEXCOORD3;
#endif
	[[vk::location(4)]] float ribbon_across : TEXCOORD4;
	[[vk::location(5)]] float3 normal : TEXCOORD5;
	[[vk::location(6)]] nointerpolation uint lighting : TEXCOORD6;						//The emitter's [wrap << 16 | roundness << 8 | normal mode]
	[[vk::location(7)]] float2 hue_coefficients : TEXCOORD7;
};

//Plain copy of tfx_ribbon_output without I/O attributes, so lit ribbon vertex shaders never emit tfx_ribbon_output as a non-IO WGSL struct
struct tfx_ribbon_vertex_data {
	float4 position;
	float3 tex_coord;
	int3 texture_indexes;
	float4 intensity_curved_alpha_map;
#if !defined(TFX_FIXED_BINDINGS)
	uint image_index;
#endif
	float ribbon_across;
	float2 hue_coefficients;
};

tfx_ribbon_vertex_data tfx_ribbon_draw_data(tfx_ribbon_bucket_globals push, tfx_ribbon_input input) {
	const tfx_view_uniforms camera = tfx_load_view(push.uniform_index);
	tfx_ribbon_vertex_data output;
	output.position = mul(camera.projection, mul(camera.view, float4(input.position, 1.0)));
	output.position.xy += float2(push.ndc_offset_x, push.ndc_offset_y) * output.position.w;

	const float ribbon_position = float((input.segment_index & 0x007FF000u) >> 12) / 2047.0;
	//Trails pack 1 - speed_intensity_scale in bits 0..10; static ribbons leave them zero so segment_intensity is 1
	const float segment_intensity = 1.0 - float(input.segment_index & 0x7FFu) * (1.0 / 2047.0);
	const tfx_ribbon ribbon = tfx_load_ribbon(push.ribbons_index, input.ribbon_index);
	const uint3 emitter = tfx_load_ribbon_emitter_draw(push.emitters_index, (ribbon.emitter_index_phase_seed & 0xFFFFu) + push.emitter_offset);
	const uint lookup_offset = emitter.x;
	//The ribbon holds the animation frame, its emitter holds where the image starts
	const tfx_image_data image = tfx_load_image_data(push.image_data_index, emitter.y + (ribbon.texture_indexes & 0x00001FFFu));

	const float tessellation = float((input.segment_index & 0xE0000000u) >> 29);
	const float tessellation_index = float((input.segment_index & 0x1C000000u) >> 26);
	const float side = float((input.segment_index & 0x02000000u) >> 25);

	const float sampled_gradient_map = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_gradient_map_overlength, ribbon_position);
	const float sampled_intensity = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_intensity_overlength, ribbon_position);
	const float sampled_curved_alpha = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_curved_alpha_overlength, ribbon_position);
	const float sampled_alpha_sharpness = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_alpha_sharpness_overlength, ribbon_position);
	//The ribbon's hue overtime in turns is in the high half of scale, and the hue over length graph is in degrees
	const float hue_turns = tfx_half_to_float(ribbon.scale >> 16) + tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_hue_overlength, ribbon_position) * (1.0 / 360.0);

	//The images are sprite sheets in a texture array, so a texture repeating along the ribbon ping pongs: every other wrap runs backwards,
	//which leaves no flipped one segment seam where it wraps. The uv rect is the whole of the shape's own image, so a repeat sampler could replace this
	const float scaled_position = ribbon_position * input.uv_offset_scale.y + input.uv_offset_scale.x;
	const float wrap_index = floor(scaled_position);
	float wrap_fraction = frac(scaled_position);
	//GLSL's mod, which unlike fmod is never negative
	if (wrap_index - 2.0 * floor(wrap_index * 0.5) == 1.0) {
		wrap_fraction = 1.0 - wrap_fraction;
	}

	const float ribbon_across = (tessellation_index / tessellation) * 0.5 + side * 0.5;
	output.ribbon_across = ribbon_across;
	const float2 ribbon_intensity_gradient_map = tfx_unpack_sscaled16x2(ribbon.intensity_gradient_map) * tfx_color_unpack_scale;
	const float2 ribbon_curved_alpha = tfx_unpack_sscaled16x2(ribbon.curved_alpha) * tfx_color_unpack_scale;

#if !defined(TFX_FIXED_BINDINGS)
	output.image_index = image.texture_array_index >> 16;
#endif
	output.tex_coord = float3(wrap_fraction * (image.uv.z - image.uv.x) + image.uv.x, ribbon_across * (image.uv.w - image.uv.y) + image.uv.y, float(image.texture_array_index & 0xFFFFu));
	//.z is the emitter's alpha threshold for tfx_ribbon_cutout_fragment, 0 to 255
	output.texture_indexes = int3(int((ribbon.texture_indexes & 0xFF000000u) >> 24), int((ribbon.texture_indexes & 0x00FF0000u) >> 16), int(saturate(asfloat(emitter.z)) * 255.0 + 0.5));
	output.intensity_curved_alpha_map = float4(sampled_intensity * ribbon_intensity_gradient_map.x * segment_intensity, sampled_curved_alpha * ribbon_curved_alpha.x,
		sampled_alpha_sharpness * ribbon_curved_alpha.y, sampled_gradient_map * ribbon_intensity_gradient_map.y);
	output.hue_coefficients = tfx_hue_coefficients(hue_turns * 6.28318531, output.intensity_curved_alpha_map.x);
	return output;
}

tfx_ribbon_output tfx_ribbon_draw(tfx_ribbon_bucket_globals push, tfx_ribbon_input input) {
	const tfx_ribbon_vertex_data data = tfx_ribbon_draw_data(push, input);
	tfx_ribbon_output output;
	output.position = data.position;
	output.tex_coord = data.tex_coord;
	output.texture_indexes = data.texture_indexes;
	output.intensity_curved_alpha_map = data.intensity_curved_alpha_map;
#if !defined(TFX_FIXED_BINDINGS)
	output.image_index = data.image_index;
#endif
	output.ribbon_across = data.ribbon_across;
	output.hue_coefficients = data.hue_coefficients;
	return output;
}

//--- Particle_shading

//color is the image times the ramp with intensity, coverage the image's alpha faded by curved alpha, alpha the final alpha with the ramp's
struct tfx_particle_shade {
	float3 color;
	float coverage;
	float alpha;
};

//A grey-axis hue rotation's first two circulant coefficients times intensity; the third is intensity minus both
float2 tfx_hue_coefficients(float hue_radians, float intensity) {
	float sine;
	float cosine;
	sincos(hue_radians, sine, cosine);
	const float third = (1.0 - cosine) / 3.0;
	const float root_third_sine = sine * 0.57735027;
	return float2(cosine + third, third - root_third_sine) * intensity;
}

//Rotates the ramp color's hue and applies intensity, with tfx_hue_coefficients. Hue 0 is ramp_rgb * intensity exactly
float3 tfx_apply_hue(float3 ramp_rgb, float2 hue_coefficients, float intensity) {
	const float third_coefficient = intensity - hue_coefficients.x - hue_coefficients.y;
	return max(hue_coefficients.x * ramp_rgb + hue_coefficients.y * ramp_rgb.gbr + third_coefficient * ramp_rgb.brg, 0.0);
}

//A billboard or ribbon pixel: the image's red picks the color ramp column, and curved alpha fades the image's alpha
tfx_particle_shade tfx_shade_particle_parts(float3 tex_coord, int3 texture_indexes, float4 intensity_curved_alpha_map, float2 hue_coefficients, uint image_index, uint color_ramp_texture_index, uint sampler_index) {
	const float4 texel = tfx_sample_particle_image(image_index, sampler_index, tex_coord);
	const int ramp_x = int(saturate(texel.r * intensity_curved_alpha_map.w) * 255);
	const float4 ramp_texel = tfx_load_color_ramp(color_ramp_texture_index, int3(ramp_x, texture_indexes.x, texture_indexes.y));
	const float3 ramp_rgb = tfx_apply_hue(ramp_texel.rgb, hue_coefficients, intensity_curved_alpha_map.x);
	const float ramp_alpha = min(1.0, ramp_texel.a * intensity_curved_alpha_map.x);
	const float curved_alpha = 1.0 - smoothstep(texel.a * intensity_curved_alpha_map.z, texel.a, 1.0 - intensity_curved_alpha_map.y);
	tfx_particle_shade shade;
	shade.color = texel.rgb * ramp_rgb;
	shade.coverage = texel.a * curved_alpha;
	shade.alpha = shade.coverage * ramp_alpha;
	return shade;
}

//Premultiplied alpha, so blend with ONE, ONE_MINUS_SRC_ALPHA
float4 tfx_premultiply(tfx_particle_shade shade) {
	return float4(shade.color * shade.coverage, shade.alpha);
}

float4 tfx_shade_particle(float3 tex_coord, int3 texture_indexes, float4 intensity_curved_alpha_map, float2 hue_coefficients, uint image_index, uint color_ramp_texture_index, uint sampler_index) {
	return tfx_premultiply(tfx_shade_particle_parts(tex_coord, texture_indexes, intensity_curved_alpha_map, hue_coefficients, image_index, color_ramp_texture_index, sampler_index));
}

tfx_particle_shade tfx_shade_billboard_fields(float2 uv, uint2 indexes, float4 intensity_curved_alpha_map, float2 hue_coefficients) {
	const float3 tex_coord = float3(uv, float(indexes.x & 0xFFFFu));
	const int3 texture_indexes = int3(int(indexes.y & 0xFFu), int((indexes.y >> 8) & 0xFFu), 0);
	const float fade = 1.0 - float(indexes.y >> 24) * (1.0 / 255.0);
	//The fixed bindings have no indexes to read, and the draw constants they'd come with are the vertex shader's
#if defined(TFX_FIXED_BINDINGS)
	tfx_particle_shade shade = tfx_shade_particle_parts(tex_coord, texture_indexes, intensity_curved_alpha_map, hue_coefficients, 0, 0, 0);
#else
	const tfx_billboard_push push = tfx_billboard_entry_push();
	tfx_particle_shade shade = tfx_shade_particle_parts(tex_coord, texture_indexes, intensity_curved_alpha_map, hue_coefficients, indexes.x >> 16, push.color_ramp_texture_index, push.sampler_index);
#endif
	shade.coverage *= fade;
	shade.alpha *= fade;
	return shade;
}

//A billboard pixel from its varyings, for tfx_billboard_fragment, tfx_billboard_cutout_fragment and a host's own billboard fragments
[ForceInline]	//Or Slang's WGSL copies the varyings struct with @interpolate and no @location, which naga rejects
tfx_particle_shade tfx_shade_billboard_parts(tfx_billboard_output input) {
	return tfx_shade_billboard_fields(input.uv, input.indexes, input.intensity_curved_alpha_map, input.hue_coefficients);
}

//Overload for lit billboard fragments so they don't construct a local tfx_billboard_output, which Slang's WGSL stamps with duplicate @location(0)
[ForceInline]	//For WGSL, see tfx_shade_billboard_parts
tfx_particle_shade tfx_shade_billboard_parts(tfx_lit_billboard_output input) {
	return tfx_shade_billboard_fields(input.uv, input.indexes, input.intensity_curved_alpha_map, input.hue_coefficients);
}

//Below this many pixels across, a ribbon starts dropping fragments because the rasteriser only covers pixels whose centre falls
//inside it, and a continuous ribbon breaks into dashes. Fading it out as it nears that width trades a tail that vanishes early for one that disintegrates
static const float tfx_min_ribbon_pixels = 1.5;

//A ribbon pixel from its varyings, for tfx_ribbon_fragment, tfx_ribbon_cutout_fragment and a host's own ribbon fragments
[ForceInline]	//For WGSL, see tfx_shade_billboard_parts
tfx_particle_shade tfx_shade_ribbon_parts(tfx_ribbon_output input) {
#if defined(TFX_FIXED_BINDINGS)
	return tfx_shade_particle_parts(input.tex_coord, input.texture_indexes, input.intensity_curved_alpha_map, input.hue_coefficients, 0, 0, 0);
#else
	const tfx_ribbon_bucket_globals push = tfx_ribbon_push_constants;
	return tfx_shade_particle_parts(input.tex_coord, input.texture_indexes, input.intensity_curved_alpha_map, input.hue_coefficients, input.image_index, push.color_ramp_texture_index, push.sampler_index);
#endif
}

[ForceInline]	//For WGSL, see tfx_shade_billboard_parts
tfx_particle_shade tfx_shade_ribbon_parts(tfx_lit_ribbon_output input) {
#if defined(TFX_FIXED_BINDINGS)
	return tfx_shade_particle_parts(input.tex_coord, input.texture_indexes, input.intensity_curved_alpha_map, input.hue_coefficients, 0, 0, 0);
#else
	const tfx_ribbon_bucket_globals push = tfx_ribbon_push_constants;
	return tfx_shade_particle_parts(input.tex_coord, input.texture_indexes, input.intensity_curved_alpha_map, input.hue_coefficients, input.image_index, push.color_ramp_texture_index, push.sampler_index);
#endif
}

//1 for a ribbon at least tfx_min_ribbon_pixels wide, falling to 0 as it thins
float tfx_thin_ribbon_fade(float ribbon_across) {
	//fwidth is how far across the ribbon one pixel steps, so its reciprocal is the ribbon's width in pixels
	const float across_per_pixel = fwidth(ribbon_across);
	const float ribbon_pixels = across_per_pixel > 0.0 ? 1.0 / across_per_pixel : tfx_min_ribbon_pixels;
	return smoothstep(0.0, tfx_min_ribbon_pixels, ribbon_pixels);
}

//---- Lighting

//The lit twins of the billboard and ribbon draws, for layers with tfxLayerFlags_lit. The color the unlit fragments output becomes the
//albedo, lit by the tfx_view_light_t in tfx_lit_view_uniforms. Pipeline state is the same as the unlit entry points'

//An albedo lit by wrapped Lambert from the view's light, plus ambient from the sky above and the ground below. Color above 1 is added
//unlit, so a particle that heat response or intensity pushes past 1 still glows on its shaded side
float3 tfx_light_particle(tfx_lit_view_uniforms view, float3 color, float3 normal, uint lighting) {
	const float wrap = float((lighting >> 16) & 0xFFu) * (1.0 / 255.0);
	const float diffuse = saturate((dot(normal, view.light_direction.xyz) + wrap) / (1.0 + wrap));
	const float3 ambient = lerp(view.ground_color.rgb, view.sky_color.rgb, normal.y * 0.5 + 0.5);
	return min(color, 1.0) * (view.light_color.rgb * diffuse + ambient) + max(color - 1.0, 0.0);
}

//The roundness bends a flat quad's normal into a sphere across it
[ForceInline]	//For WGSL, see tfx_shade_billboard_parts
float3 tfx_lit_billboard_normal(tfx_lit_billboard_output input) {
	const float2 bend = input.quad * (float((input.lighting >> 8) & 0xFFu) * (1.0 / 255.0));
	return tfx_safe_normalize(input.normal * sqrt(saturate(1.0 - dot(bend, bend))) + input.tangent * bend.x + input.bitangent * bend.y);
}

[ForceInline]	//For WGSL, see tfx_shade_billboard_parts
tfx_billboard_output tfx_unlit_billboard(tfx_lit_billboard_output input) {
	tfx_billboard_output output;
	output.position = input.position;
	output.uv = input.uv;
	output.indexes = input.indexes;
	output.intensity_curved_alpha_map = input.intensity_curved_alpha_map;
	output.hue_coefficients = input.hue_coefficients;
	return output;
}

tfx_lit_view_uniforms tfx_lit_billboard_view() {
#if defined(TFX_FIXED_BINDINGS)
	return tfx_load_lit_view(0);
#else
	return tfx_load_lit_view(tfx_billboard_entry_push().uniform_index);
#endif
}

[ForceInline]	//For WGSL, see tfx_shade_billboard_parts
tfx_ribbon_output tfx_unlit_ribbon(tfx_lit_ribbon_output input) {
	tfx_ribbon_output output;
	output.position = input.position;
	output.tex_coord = input.tex_coord;
	output.texture_indexes = input.texture_indexes;
	output.intensity_curved_alpha_map = input.intensity_curved_alpha_map;
#if !defined(TFX_FIXED_BINDINGS)
	output.image_index = input.image_index;
#endif
	output.ribbon_across = input.ribbon_across;
	output.hue_coefficients = input.hue_coefficients;
	return output;
}

tfx_lit_view_uniforms tfx_lit_ribbon_view() {
#if defined(TFX_FIXED_BINDINGS)
	return tfx_load_lit_view(0);
#else
	return tfx_load_lit_view(tfx_ribbon_push_constants.uniform_index);
#endif
}

//--- Playback_helpers

//The playback passes turn baked frames into live instances, one thread per sprite or ribbon in the frame, interpolating each from its
//captured self in the frame before

static const uint tfx_playback_group_size = 128;

//The offsets are a running total per animation instance, so the instance a thread is in is the count of totals at or below it
uint tfx_playback_instance_index(uint offsets_index, uint animation_instances_total, uint index) {
	uint instance_index = 0;
	for (uint instance = 0; instance < animation_instances_total; ++instance) {
		instance_index += uint(tfx_load_offset(offsets_index, instance_index) <= index);
	}
	return instance_index;
}

//How far between this baked frame and the next the animation is, 0 to 1
float tfx_playback_frame_lerp(tfx_animation_instance animation) {
	const float frame_time = (animation.current_time / animation.animation_length_in_time) * float(animation.frame_count);
	return frame_time - floor(frame_time);
}

//==================================================================================================================================
//        Compute_Shaders
//==================================================================================================================================

//----------------------------------------------------------------------------------------------------------------------------------
//        GPU_Simulation
//----------------------------------------------------------------------------------------------------------------------------------

//The reference GPU particle kernel. One dispatch per tfx_gpu_particle_dispatch_t from tfx_GetGPUParticleFrame, one thread per ring
//slot. Each thread runs every tick record of the fetch in registers, mirroring the CPU's control, instance and age passes in their
//order, and writes its instance on the last tick. Ring positions count from the tick's head, so a slot that is bumped and reused
//within one fetch just ingests its new occupant at the tick it was spawned: from a spawn row, or generated from the tick's spawn block
//when the tick is flagged generated (see the spawn generation section).
//Its buffers are declared with every other resource, in the shared code's resource bindings

//--- Buffer_rows

//The GPU particle buffers' rows, each the byte for byte mirror of its C struct in timelinefx.h. Check the SPIR-V member offsets after changing either side

//Mirrors tfx_gpu_particle_hot_t
struct tfx_gpu_particle_hot {
	float3 position;
	uint flags;
	float3 velocity;
	float age;							//Milliseconds
};

//Mirrors tfx_gpu_particle_cold_t
struct tfx_gpu_particle_cold {
	uint uid;
	float inv_max_age;
	uint velocity_normal;
	float base_velocity;
	float base_weight;
	float base_size_x;
	float base_size_y;
	float intensity_factor;
	float random_color;
	uint rotation_offsets;
	float base_roll_spin;
	float base_pitch_spin;
	float base_yaw_spin;
	float image_start_frame;
	uint spawn_location;
	uint user_value;					//The spawn location's user data unless after_spawn changed it, 0 without a location
};

//Mirrors tfx_gpu_particle_noise_t
struct tfx_gpu_particle_noise {
	float3 offset;						//Authored units, zero for white noise
	float resolution;
};

//Mirrors tfx_gpu_particle_spawn_t
struct tfx_gpu_particle_spawn {
	tfx_gpu_particle_hot hot;
	tfx_gpu_particle_cold cold;
	tfx_gpu_particle_noise noise;
};

//Mirrors tfx_gpu_particle_tick_t
struct tfx_gpu_particle_tick {
	uint head;
	uint count;
	uint spawn_count;
	uint upload_offset;
	float frame_length;					//Milliseconds
	float update_time;					//Seconds
	float overall_scale;
	float velocity_adjuster;
	float drag_alpha;
	float acceleration_scale;
	float drag_alpha_variation;
	float acceleration_scale_variation;
	uint force_offset;					//Row of the first force row in the same buffer
	uint force_count;
	uint flags;							//tfxGPUParticleTickFlags
	float location_age_offset;			//Milliseconds the later ticks of the fetch added to an unpaused location's age
};

//Mirrors tfx_gpu_particle_dispatch_t
struct tfx_gpu_particle_dispatch {
	uint base;
	uint capacity;
	uint first_tick;
	uint tick_count;
	uint slot_start;
	uint slot_count;
	uint flags;
	uint graph_offset;
	uint property_index;				//gpu property index << 16 | the effect hue as snorm16 in the low 16 bits, see tfx_dispatch_effect_hue
	uint instance_start;
	uint previous_instance_start;
	uint bumped_since_write;
	uint spawned_since_write;
	float global_intensity;
	float global_stretch;
	float image_frame_rate;
	float end_frame;
	float emitter_roll;
	uint location_offset;
	uint location_count;
	float4 emitter_rotation;			//Quaternion xyzw
	float3 handle;
	float noise_swerve_gain_minus_one;
	float noise_speed_gain_minus_swerve_gain;
	uint key;							//The host's tfx_SetTemplateEmitterGPUKey / tfx_SetEffectGPUKey, which the library never reads
	float location_delay;				//The emitter's spawn delay, waited out from each location's age
	float location_loop_length;			//0 if the emitter doesn't loop
};

//Mirrors tfx_gpu_spawn_location_t
struct tfx_gpu_spawn_location {
	float3 position;
	uint local_id;						//slot | generation, tfxINVALID when the slot is empty
	uint2 packed_rotation;				//16 bit snorm: .x = X|Y, .y = Z|W
	float age;							//Milliseconds, after the last tick of the fetch
	uint paused;
};

//Mirrors tfx_gpu_particle_force_t. Every float3 starts on a 16 byte offset, so std430 matches the C layout
struct tfx_gpu_particle_force {
	uint type_flags;
	float strength;
	float falloff_scale;
	float front;
	float3 origin;
	float radial_ratio;
	float3 axis;						//Vortex axis, or the summed wind flow
	float axial_ratio;
	float4 profile;						//from, curve1, curve2, to
};

//Mirrors tfx_gpu_particle_vortex_fluctuation_t, the row after a fluctuating vortex
struct tfx_gpu_particle_vortex_fluctuation {
	float3 reference;
	uint lobes;
	float3 reference_turn;
	float turn_offset_0;
	float3 harmonic_cos;
	float turn_offset_1;
	float3 harmonic_sin;
	float turn_offset_2;
};

//Mirrors tfx_gpu_particle_push_t
struct tfx_gpu_particle_push {
	uint dispatch_index;
	uint hot_buffer_index;
	uint cold_buffer_index;
	uint noise_buffer_index;
	uint instance_buffer_index;
	uint graph_buffer_index;
	uint dispatch_buffer_index;
	uint tick_buffer_index;
	uint spawn_buffer_index;
	uint location_buffer_index;
	uint cold_base;						//Each base is the row its section starts at in its buffer
	uint noise_base;
	uint tick_base;
	uint spawn_base;
	uint location_base;
	uint padding;
};

//--- Noise_fields

//Noise fields for the GPU particle kernel, scalar ports of the CPU's wide noise in timelinefx_internal.h. Every hash, prime and
//operation order follows the CPU so the two only differ by rounding.

static const float tfx_noise_epsilon = 1e-12;
static const float tfx_noise_offset = 100.0;			//tfxWIDENOISEOFFSET
static const float tfx_simplex_kernel_radius_squared = 0.5;	//tfxSIMPLEX_KERNEL_RADIUS_SQUARED
static const float tfx_curl_scale = 30.857;

//---- Simplex noise, tfx__wide_simplex_cell and friends

//Named corners rather than arrays, so nothing is left for a driver to index dynamically or spill to scratch
struct tfx_simplex_cell {
	float3 offset0, offset1, offset2, offset3;
	uint hash0, hash1, hash2, hash3;
};

tfx_simplex_cell tfx_simplex_cell_at(float3 position) {
	const float skew = (position.x + (position.y + position.z)) * (1.0 / 3.0);
	const float3 cell = floor(position + skew);
	const float unskew = ((cell.x + cell.y) + cell.z) * (1.0 / 6.0);
	const float3 offset0 = position - (cell - unskew);

	const bool x_ge_y = offset0.x >= offset0.y;
	const bool y_ge_z = offset0.y >= offset0.z;
	const bool x_ge_z = offset0.x >= offset0.z;
	const uint3 first_step = uint3(x_ge_y && x_ge_z ? 1u : 0u, !x_ge_y && y_ge_z ? 1u : 0u, !(x_ge_z || y_ge_z) ? 1u : 0u);
	const uint3 second_step = uint3(x_ge_y || x_ge_z ? 1u : 0u, !x_ge_y || y_ge_z ? 1u : 0u, !(y_ge_z && x_ge_z) ? 1u : 0u);

	tfx_simplex_cell result;
	result.offset0 = offset0;
	result.offset1 = (offset0 - float3(first_step)) + (1.0 / 6.0);
	result.offset2 = (offset0 - float3(second_step)) + (1.0 / 3.0);
	result.offset3 = offset0 - 0.5;

	//floor() is already integral, so the truncating convert is exact for negative cells too
	const uint3 primes = uint3(1619u, 31337u, 6971u);
	const uint3 lattice = uint3(int3(cell)) * primes;
	const uint3 first_corner = lattice + first_step * primes;
	const uint3 second_corner = lattice + second_step * primes;
	const uint3 last_corner = lattice + primes;
	result.hash0 = tfx_seedgen((lattice.x + lattice.y) ^ lattice.z);
	result.hash1 = tfx_seedgen((first_corner.x + first_corner.y) ^ first_corner.z);
	result.hash2 = tfx_seedgen((second_corner.x + second_corner.y) ^ second_corner.z);
	result.hash3 = tfx_seedgen((last_corner.x + last_corner.y) ^ last_corner.z);
	return result;
}

float tfx_simplex_falloff(float3 offset) {
	return max(((tfx_simplex_kernel_radius_squared - offset.x * offset.x) - offset.y * offset.y) - offset.z * offset.z, 0.0);
}

//Perlin's 12 edge gradient, picked by the low 4 hash bits as tfx__wide_simplex_corner_edge does
float3 tfx_simplex_corner_edge(uint hash) {
	const bool u_is_x = (hash & 8u) == 0u;
	const bool v_is_y = (hash & 12u) == 0u;
	const bool v_is_x = (hash & 13u) == 12u;
	const bool v_is_z = !(v_is_y || v_is_x);
	const float u_signed_one = (hash & 1u) != 0u ? -1.0 : 1.0;
	const float v_signed_one = (hash & 2u) != 0u ? -1.0 : 1.0;
	return float3(u_is_x ? u_signed_one : (v_is_x ? v_signed_one : 0.0),
				  !u_is_x ? u_signed_one : (v_is_y ? v_signed_one : 0.0),
				  v_is_z ? v_signed_one : 0.0);
}

float tfx_simplex_corner(uint hash, float3 offset) {
	const float3 edge = tfx_simplex_corner_edge(hash);
	float falloff = tfx_simplex_falloff(offset);
	falloff *= falloff;
	falloff *= falloff;
	return falloff * (edge.x * offset.x + (edge.y * offset.y + edge.z * offset.z));
}

float tfx_simplex_noise_3d(float3 position) {
	const tfx_simplex_cell cell = tfx_simplex_cell_at(position);
	float sum = tfx_simplex_corner(cell.hash0, cell.offset0);
	sum += tfx_simplex_corner(cell.hash1, cell.offset1);
	sum += tfx_simplex_corner(cell.hash2, cell.offset2);
	sum += tfx_simplex_corner(cell.hash3, cell.offset3);
	return sum * 32.0;
}

//tfx__wide_simplex_noise_3d_gradient: without the x32, which tfx_curl_scale carries
//d/dp of falloff^4 * dot(edge, offset), which is falloff^4 * edge - 8 * falloff^3 * dot * offset
float3 tfx_simplex_corner_gradient(uint hash, float3 offset) {
	const float3 edge = tfx_simplex_corner_edge(hash);
	const float falloff = tfx_simplex_falloff(offset);
	const float falloff_squared = falloff * falloff;
	const float falloff_fourth = falloff_squared * falloff_squared;
	const float dot_edge = edge.x * offset.x + (edge.y * offset.y + edge.z * offset.z);
	const float offset_scale = (-8.0 * (falloff_squared * falloff)) * dot_edge;
	return falloff_fourth * edge + offset_scale * offset;
}

float3 tfx_simplex_noise_3d_gradient(float3 position) {
	const tfx_simplex_cell cell = tfx_simplex_cell_at(position);
	float3 gradient = tfx_simplex_corner_gradient(cell.hash0, cell.offset0);
	gradient += tfx_simplex_corner_gradient(cell.hash1, cell.offset1);
	gradient += tfx_simplex_corner_gradient(cell.hash2, cell.offset2);
	gradient += tfx_simplex_corner_gradient(cell.hash3, cell.offset3);
	return gradient;
}

//---- The four algorithms as a unit direction (curl is left unnormalised, as on the CPU)

float3 tfx_noise_normalise(float3 noise) {
	return noise * rsqrt(max(dot(noise, noise), tfx_noise_epsilon));
}

//tfx__wide_apply_noise_simplex_force: three decorrelated samples of one field
float3 tfx_simplex_noise_direction(float3 sample_position, float life) {
	const float shift = tfx_noise_offset + life;
	return tfx_noise_normalise(float3(tfx_simplex_noise_3d(sample_position),
									  tfx_simplex_noise_3d(float3(sample_position.x, sample_position.y + shift, sample_position.z)),
									  tfx_simplex_noise_3d(float3(sample_position.x, sample_position.y, sample_position.z + shift))));
}

//tfx__wide_apply_noise_curl_force: Bridson curl from the analytic gradients of three potentials
float3 tfx_curl_noise_direction(float3 sample_position, float life) {
	const float psi2_shift = tfx_noise_offset + life;
	const float psi3_shift = (tfx_noise_offset + tfx_noise_offset) + life;
	const float3 psi1 = tfx_simplex_noise_3d_gradient(sample_position);
	const float3 psi2 = tfx_simplex_noise_3d_gradient(sample_position + psi2_shift);
	const float3 psi3 = tfx_simplex_noise_3d_gradient(sample_position + psi3_shift);
	return float3(psi3.y - psi2.z, psi1.z - psi3.x, psi2.x - psi1.y) * tfx_curl_scale;
}

float3 tfx_value_noise_direction(float3 sample_position) {
	return tfx_noise_normalise(tfx_value_noise_3d(sample_position));
}

//tfx__wide_apply_white_noise_force's direction, already scaled by the inverse length the CPU folds into its amplitude
float3 tfx_white_noise_direction(uint uid, float age, float noise_resolution) {
	const float inv_period_scale = 1.0 / (250.0 * 300.0);
	const uint axis_x = 0x1b56c4f9u;
	const uint axis_y = 0x68e31da4u;
	const uint axis_z = 0xb5297a4du;
	const uint axis_phase = 0x27d4eb2fu;

	const float phase_offset = (tfx_white_unit(uid, axis_phase) * 0.5 + 0.5) * 256.0;
	const float phase = phase_offset + age * (noise_resolution * inv_period_scale);
	const uint bucket = uint(int(phase));
	float fraction = phase - float(int(bucket));
	fraction = fraction * fraction * (3.0 - 2.0 * fraction);

	const uint direction_seed = tfx_seedgen(bucket ^ uid);
	const uint next_direction_seed = tfx_seedgen((bucket + 1u) ^ uid);
	const float one_minus_fraction = 1.0 - fraction;
	const float3 noise = float3(tfx_white_unit(direction_seed, axis_x) * one_minus_fraction + tfx_white_unit(next_direction_seed, axis_x) * fraction,
								tfx_white_unit(direction_seed, axis_y) * one_minus_fraction + tfx_white_unit(next_direction_seed, axis_y) * fraction,
								tfx_white_unit(direction_seed, axis_z) * one_minus_fraction + tfx_white_unit(next_direction_seed, axis_z) * fraction);
	return noise * rsqrt(max(dot(noise, noise), tfx_noise_epsilon));
}

//tfx__wide_split_medium_velocity: steer and surge against the particle's heading by the two noise gains
float3 tfx_split_medium_velocity(float3 travel, float3 medium, float swerve_gain_minus_one, float speed_gain_minus_swerve_gain) {
	const float length_squared = dot(travel, travel);
	const float inverse_length = rsqrt(max(length_squared, 1e-8));
	travel *= inverse_length;
	const float movement_fade = length_squared * (inverse_length * inverse_length);
	const float swerve_gain = movement_fade * swerve_gain_minus_one + 1.0;
	const float along_scale = dot(medium, travel) * (movement_fade * speed_gain_minus_swerve_gain);
	return along_scale * travel + swerve_gain * medium;
}

//--- Spawn_generation

//Spawn generation for GPU particles, the mirror of tfx__generate_gpu_spawn: one particle from a tick's spawn block, its location's run and
//multipliers. Everything here is a pure function of its arguments, so a test entry compiled with slangc -target cpp can be checked
//against the library. Change the two together.

//--- Spawn_constants

//tfx_gpu_spawn_block_flag_bits
static const uint tfx_spawn_relative = 1 << 0;
static const uint tfx_spawn_random_color = 1 << 1;
static const uint tfx_spawn_random_start_frame = 1 << 2;
static const uint tfx_spawn_base_uniform_size = 1 << 3;
static const uint tfx_spawn_spin_pitch_and_yaw = 1 << 4;
static const uint tfx_spawn_specify_pitch = 1 << 5;
static const uint tfx_spawn_specify_yaw = 1 << 6;
static const uint tfx_spawn_specify_roll = 1 << 7;
static const uint tfx_spawn_relative_angle = 1 << 8;
static const uint tfx_spawn_emission_cone = 1 << 9;
static const uint tfx_spawn_noise_offsets = 1 << 10;
static const uint tfx_spawn_noise_resolution = 1 << 11;
static const uint tfx_spawn_user = 1 << 12;
static const uint tfx_spawn_fill_area = 1 << 13;
static const uint tfx_spawn_open_ends = 1 << 14;
static const uint tfx_spawn_uniform_distribution = 1 << 15;
static const uint tfx_spawn_shape = 1 << 16;
static const uint tfx_spawn_grid = 1 << 17;
static const uint tfx_spawn_grid_random = 1 << 18;
static const uint tfx_spawn_grid_backwards = 1 << 19;
static const uint tfx_spawn_stepped_emission = 1 << 20;
static const uint tfx_spawn_stepped_roll = 1 << 21;
static const uint tfx_spawn_surface_tilt = 1 << 22;

//tfx_angle_step_distribution and tfx_angle_step_flag_bits
static const uint tfx_step_ping_pong = 2;
static const uint tfx_step_shuffled = 3;
static const uint tfx_step_restart_each_spawn = 1 << 0;
static const uint tfx_step_ring = 1 << 1;
static const uint tfx_step_cap = 1 << 2;

//tfx_emission_type and tfx_emission_direction values the shapes use
static const uint tfx_emission_area = 1;
static const uint tfx_emission_line = 2;
static const uint tfx_emission_ellipse = 3;
static const uint tfx_emission_cylinder = 4;
static const uint tfx_emission_disc = 9;
static const uint tfx_direction_inwards = 0;
static const uint tfx_direction_outwards = 1;
static const uint tfx_direction_bothways = 2;
static const uint tfx_direction_surface = 4;

//tfx_gpu_spawn_run_flag_bits
static const uint tfx_spawn_run_rotated = 1 << 0;
static const uint tfx_spawn_run_scale_life = 1 << 1;
static const uint tfx_spawn_run_has_endpoints = 1 << 2;

//tfx_spawn_hash_axis
static const uint tfx_spawn_axis_life = 0x51a70001u;
static const uint tfx_spawn_axis_random_color = 0x51a70002u;
static const uint tfx_spawn_axis_start_frame = 0x51a70003u;
static const uint tfx_spawn_axis_width = 0x51a70004u;
static const uint tfx_spawn_axis_height = 0x51a70005u;
static const uint tfx_spawn_axis_weight = 0x51a70006u;
static const uint tfx_spawn_axis_roll_spin = 0x51a70007u;
static const uint tfx_spawn_axis_pitch_spin = 0x51a70008u;
static const uint tfx_spawn_axis_yaw_spin = 0x51a70009u;
static const uint tfx_spawn_axis_pitch_offset = 0x51a7000au;
static const uint tfx_spawn_axis_yaw_offset = 0x51a7000bu;
static const uint tfx_spawn_axis_roll_offset = 0x51a7000cu;
static const uint tfx_spawn_axis_splatter_z = 0x51a7000du;
static const uint tfx_spawn_axis_splatter_phi = 0x51a7000eu;
static const uint tfx_spawn_axis_splatter_radius = 0x51a7000fu;
static const uint tfx_spawn_axis_cone_z = 0x51a70010u;
static const uint tfx_spawn_axis_cone_phi = 0x51a70011u;
static const uint tfx_spawn_axis_noise_x = 0x51a70012u;
static const uint tfx_spawn_axis_noise_y = 0x51a70013u;
static const uint tfx_spawn_axis_noise_z = 0x51a70014u;
static const uint tfx_spawn_axis_shape_side = 0x51a70015u;
static const uint tfx_spawn_axis_shape_u = 0x51a70016u;
static const uint tfx_spawn_axis_shape_v = 0x51a70017u;
static const uint tfx_spawn_axis_shape_w = 0x51a70018u;
static const uint tfx_spawn_axis_sequence_theta = 0x51a70019u;
static const uint tfx_spawn_axis_sequence_phi = 0x51a7001au;
static const uint tfx_spawn_axis_sequence_radius = 0x51a7001bu;
static const uint tfx_spawn_axis_emission_jitter = 0x51a7001cu;
static const uint tfx_spawn_axis_roll_jitter = 0x51a7001du;
//Must match tfxSPAWN_IMPULSE_HASH_AXIS, which tfx_apply_velocity relaunches looping singles on
static const uint tfx_spawn_impulse_hash_axis = 0x2545f491u;
//tfxGOLDEN_ANGLE
static const float tfx_spawn_golden_angle = 2.39996323;

//--- Spawn_rows

//tfx_gpu_spawn_block_t is five 64 byte rows of the tick array, read through a view per row
struct tfx_gpu_spawn_block_a {
	uint uid_base;
	uint flags;
	uint run_row;						//From the block's first row
	uint run_count;
	float3 emission_direction;
	float emission_cone_cosine;
	float3 handle;
	float splatter;
	float3 noise_step_offset;
	float noise_resolution;
};

struct tfx_gpu_spawn_block_b {
	float3 angle_offsets;				//Pitch, yaw, roll
	float animation_frames;
	float2 size;
	float2 size_variation;
	float frame_length;
	float inverse_frame_length;
	float overall_scale;
	float velocity;
	float life;
	float life_variation;
	float weight;
	float weight_variation;
};

struct tfx_gpu_spawn_block_c {
	float roll_spin;
	float pitch_spin;
	float yaw_spin;
	float roll_spin_variation;
	float pitch_spin_variation;
	float yaw_spin_variation;
	float spawn_impulse;
	float spawn_impulse_variation;
	float noise_offset_variation;
	float noise_shared_offset;
	float start_frame;
	float arc_size;						//Disc and cylinder sweep. Ellipse: the cosine of the bottom of its polar band
	float arc_offset;					//Ellipse: the cosine of the top of its polar band
	uint spawn_ordinal;
	float spawn_tween;
	float spawn_step_size;
};

//Only read when the block has tfx_spawn_shape
struct tfx_gpu_spawn_block_d {
	float3 emitter_size;
	uint shape;
	float4 shape_rotation;
	float4 emission_rotation;
	float3 local_handle;
	uint emission_direction_mode;
};

//Only read when the block has tfx_spawn_grid or a stepped flag. Scalars, so the layout matches the C struct under std430
struct tfx_gpu_spawn_block_e {
	uint grid_start;
	uint grid_point_x;
	uint grid_point_y;
	uint grid_point_z;
	float3 emission_fan_axis;
	float emission_range;
	float emission_step_jitter;
	float roll_step_jitter;
	uint step_divisions;				//Emission in the low 16 bits, roll in the high 16
	uint step_settings;					//Emission distribution | roll distribution << 2 | emission step flags << 4 | roll step flags << 8
	uint step_seed;
	uint step_padding[3];
};

//Mirrors tfx_gpu_spawn_run_t
struct tfx_gpu_spawn_run {
	uint local_id;
	uint first_spawn;
	uint count;
	uint multipliers_row;				//From the block's first row, 0xFFFFFFFF when the location has none
	float3 position;
	uint flags;
	float3 captured_position;
	float location_roll;
	uint2 packed_rotation;
	uint user_data;
	uint spawn_ordinal;
};

//Mirrors tfx_gpu_spawn_multipliers_t
struct tfx_gpu_spawn_multipliers {
	float particle_width;
	float particle_height;
	float velocity;
	float inverse_life;
	float spin;
	float intensity;
	float splatter;
	float weight;
	float noise_offset;
	float emitter_width;
	float emitter_height;
	float emitter_depth;
	uint4 padding;
};

//One generated particle, as the CPU bank holds it at spawn. image_frame is the frame at spawn, not the frame at age 0
struct tfx_generated_spawn {
	float3 position;
	float age;
	float3 velocity;
	uint uid;
	float inv_max_age;
	uint velocity_normal;
	float base_velocity;
	float base_weight;
	float2 base_size;
	float intensity_factor;
	float random_color;
	uint rotation_offsets;
	float base_roll_spin;
	float base_pitch_spin;
	float base_yaw_spin;
	float image_frame;
	uint spawn_location;
	float3 noise_offset;
	float noise_resolution;
	uint user_value;					//The location's user data by default, kept in the particle's cold row for the host's hooks
	uint user_flags;					//The particle's starting user flag bits, tfx_particle_user_flags_mask of its hot flags
};

//--- Spawn_math

//tfx__wide_unpack10bit: x in the top 10 bits, z in the bottom
float3 tfx_unpack10bit(uint packed) {
	const float one_div_511 = 1.0 / 511.0;
	return float3(float((packed >> 20) & 0x3FFu), float((packed >> 10) & 0x3FFu), float(packed & 0x3FFu)) * one_div_511 - 1.0;
}

//tfx__pack10bit_unsigned
uint tfx_pack10bit_unsigned(float3 v) {
	const uint x = uint(mad(v.x, 511.0, 511.0)) & 0x3FFu;
	const uint y = uint(mad(v.y, 511.0, 511.0)) & 0x3FFu;
	const uint z = uint(mad(v.z, 511.0, 511.0)) & 0x3FFu;
	return z | (y << 10) | (x << 20);
}

//tfx__spin_euler_to_quaternion, angles as pitch, yaw, roll
float4 tfx_spin_euler_to_quaternion(float3 angles) {
	const float sin_pitch = sin(angles.x * 0.5), cos_pitch = cos(angles.x * 0.5);
	const float sin_yaw = sin(angles.y * 0.5), cos_yaw = cos(angles.y * 0.5);
	const float sin_roll = sin(angles.z * 0.5), cos_roll = cos(angles.z * 0.5);
	return float4(
		cos_roll * sin_pitch * cos_yaw + sin_roll * cos_pitch * sin_yaw,
		cos_roll * cos_pitch * sin_yaw - sin_roll * sin_pitch * cos_yaw,
		sin_roll * cos_pitch * cos_yaw - cos_roll * sin_pitch * sin_yaw,
		cos_roll * cos_pitch * cos_yaw + sin_roll * sin_pitch * sin_yaw);
}

//tfx__quaternion_to_spin_euler
float3 tfx_quaternion_to_spin_euler(float4 q) {
	const float sin_pitch = 2.0 * (q.w * q.x - q.y * q.z);
	return float3(
		asin(clamp(sin_pitch, -1.0, 1.0)),
		atan2(2.0 * (q.w * q.y + q.z * q.x), 1.0 - 2.0 * (q.x * q.x + q.y * q.y)),
		atan2(2.0 * (q.w * q.z + q.x * q.y), 1.0 - 2.0 * (q.z * q.z + q.x * q.x)));
}

//tfx__quake_sqrt, the inverse square root with one Newton step
float tfx_quake_inverse_sqrt(float number) {
	const float half_number = number * 0.5;
	float estimate = asfloat(0x5f3759dfu - (asuint(number) >> 1));
	estimate = estimate * (1.5 - (half_number * estimate * estimate));
	return estimate;
}

//tfx__normalize_vec3_fast
float3 tfx_normalize_fast(float3 v) {
	return v * tfx_quake_inverse_sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

//tfx__vector_in_cone: z is the cosine of the angle from cone_direction and phi the turn about it
float3 tfx_vector_in_cone(float3 cone_direction, float z, float phi) {
	const float ring = sqrt(1.0 - z * z);
	const float x = ring * cos(phi);
	const float y = ring * sin(phi);
	float3 random_vector = float3(x, y, z);
	//On either pole there is no rotation axis, so mirror the sample for the south pole
	if (cone_direction.x == 0.0 && cone_direction.y == 0.0) {
		if (cone_direction.z < 0.0) {
			random_vector.z = -z;
		}
		return random_vector;
	}
	const float3 rotation_axis = tfx_normalize_fast(float3(-cone_direction.y, cone_direction.x, 0.0));
	const float rotation_angle = acos(clamp(cone_direction.z, -1.0, 1.0));
	const float cosine = cos(rotation_angle);
	const float sine = sin(rotation_angle);
	const float dot_axis = rotation_axis.x * x + rotation_axis.y * y;
	return random_vector * cosine + cross(rotation_axis, random_vector) * sine + rotation_axis * dot_axis * (1.0 - cosine);
}

//--- Grid_and_sequences

//tfx__radical_inverse
float tfx_radical_inverse(uint index, uint base) {
	const float inverse_base = 1.0 / float(base);
	float digit_scale = inverse_base;
	float result = 0.0;
	while (index != 0) {
		result += float(index % base) * digit_scale;
		digit_scale *= inverse_base;
		index /= base;
	}
	return result;
}

//tfx__shifted_sequence
float tfx_shifted_sequence(uint sequence_index, uint base, uint uid_base, uint axis) {
	const float unit = tfx_radical_inverse(sequence_index, base) + tfx_hash_unit(uid_base, axis);
	return unit >= 1.0 ? unit - 1.0 : unit;
}

//tfx__grid_march_length
uint tfx_grid_march_length(uint shape, uint flags, uint3 grid_points) {
	const uint x = grid_points.x, y = grid_points.y, z = grid_points.z;
	if (shape == tfx_emission_area) {
		if ((flags & tfx_spawn_fill_area) != 0) return x * y * z;
		const uint ring = y == 1 ? x : 2 * x + 2 * (y - 2);
		if ((flags & tfx_spawn_open_ends) != 0) return z * ring;
		return z == 1 ? x * y : 2 * x * y + (z - 2) * ring;
	}
	if (shape == tfx_emission_line) return y;
	if (shape == tfx_emission_cylinder) return x * y;
	return x;
}

//tfx__hollow_area_ring_point
uint3 tfx_hollow_area_ring_point(uint ring_index, uint x, uint y) {
	const uint ring = y == 1 ? x : 2 * x + 2 * (y - 2);
	if (y == 1 || ring_index < x) {
		return uint3(ring_index, 0, 0);
	}
	if (ring_index >= ring - x) {
		return uint3(ring_index - (ring - x), y - 1, 0);
	}
	const uint side_index = ring_index - x;
	return uint3((side_index & 1) != 0 ? x - 1 : 0, 1 + side_index / 2, 0);
}

//tfx__grid_march_point
uint3 tfx_grid_march_point(uint shape, uint flags, uint3 grid_points, uint position) {
	const uint x = grid_points.x, y = grid_points.y, z = grid_points.z;
	if (shape == tfx_emission_area) {
		if ((flags & tfx_spawn_fill_area) != 0) {
			return uint3(position % x, (position / x) % y, position / (x * y));
		}
		const uint ring = y == 1 ? x : 2 * x + 2 * (y - 2);
		if ((flags & tfx_spawn_open_ends) != 0) {
			uint3 coordinates = tfx_hollow_area_ring_point(position % ring, x, y);
			coordinates.z = position / ring;
			return coordinates;
		}
		if (z == 1 || position < x * y) {
			return uint3(position % x, position / x, 0);
		}
		const uint side_position = position - x * y;
		if (side_position < (z - 2) * ring) {
			uint3 coordinates = tfx_hollow_area_ring_point(side_position % ring, x, y);
			coordinates.z = 1 + side_position / ring;
			return coordinates;
		}
		const uint end_position = side_position - (z - 2) * ring;
		return uint3(end_position % x, end_position / x, z - 1);
	}
	if (shape == tfx_emission_line) return uint3(0, position, 0);
	if (shape == tfx_emission_cylinder) return uint3(position % x, position / x, 0);
	return uint3(position, 0, 0);
}

//tfx__generate_grid_offset
float3 tfx_generate_grid_offset(tfx_gpu_spawn_block_a block_a, tfx_gpu_spawn_block_c block_c, tfx_gpu_spawn_block_d block_d, tfx_gpu_spawn_block_e block_e, uint uid, uint spawn_index, inout float3 face_normal) {
	const uint shape = block_d.shape;
	const uint3 grid_points = uint3(block_e.grid_point_x, block_e.grid_point_y, block_e.grid_point_z);
	const float3 emitter_size = block_d.emitter_size;
	const float3 half_size = emitter_size * 0.5;
	const bool hollow_area = shape == tfx_emission_area && (block_a.flags & tfx_spawn_fill_area) == 0;
	uint3 coordinates = uint3(0, 0, 0);
	if ((block_a.flags & tfx_spawn_grid_random) != 0) {
		coordinates.x = uint(tfx_hash_unit(uid, tfx_spawn_axis_shape_u) * float(grid_points.x));
		coordinates.y = uint(tfx_hash_unit(uid, tfx_spawn_axis_shape_v) * float(grid_points.y));
		coordinates.z = uint(tfx_hash_unit(uid, tfx_spawn_axis_shape_w) * float(grid_points.z));
		if (hollow_area) {
			const uint sides = (block_a.flags & tfx_spawn_open_ends) != 0 ? 4u : 6u;
			const uint side = uint(tfx_hash_unit(uid, tfx_spawn_axis_shape_side) * float(sides));
			face_normal = float3(0.0, 0.0, 0.0);
			if (side == 0) { coordinates.x = 0; face_normal.x = -1.0; }
			else if (side == 1) { coordinates.x = grid_points.x - 1; face_normal.x = 1.0; }
			else if (side == 2) { coordinates.y = 0; face_normal.y = -1.0; }
			else if (side == 3) { coordinates.y = grid_points.y - 1; face_normal.y = 1.0; }
			else if (side == 4) { coordinates.z = grid_points.z - 1; face_normal.z = 1.0; }
			else { coordinates.z = 0; face_normal.z = -1.0; }
		}
	} else {
		const uint length = tfx_grid_march_length(shape, block_a.flags, grid_points);
		const uint travel = spawn_index % length;
		const uint position = (block_a.flags & tfx_spawn_grid_backwards) != 0 ? (block_e.grid_start + length - 1 - travel) % length : (block_e.grid_start + travel) % length;
		coordinates = tfx_grid_march_point(shape, block_a.flags, grid_points, position);
		if (hollow_area) {
			face_normal.x = coordinates.x == 0 ? -1.0 : (coordinates.x == grid_points.x - 1 ? 1.0 : 0.0);
			face_normal.y = coordinates.y == 0 ? -1.0 : (coordinates.y == grid_points.y - 1 ? 1.0 : 0.0);
			face_normal.z = coordinates.z == 0 ? -1.0 : (coordinates.z == grid_points.z - 1 ? 1.0 : 0.0);
		}
	}
	if (shape == tfx_emission_area) {
		const float3 segment = emitter_size / max(float3(grid_points) - 1.0, float3(1.0, 1.0, 1.0));
		return float3(coordinates) * segment - half_size;
	}
	if (shape == tfx_emission_line) {
		return float3(0.0, float(coordinates.y) * emitter_size.y / max(float(grid_points.y) - 1.0, 1.0), 0.0);
	}
	if (shape == tfx_emission_cylinder) {
		const float theta = float(coordinates.x) * block_c.arc_size / float(grid_points.x) + block_c.arc_offset;
		return float3(cos(theta) * half_size.x, float(coordinates.y) * emitter_size.y / max(float(grid_points.y) - 1.0, 1.0), -sin(theta) * half_size.z);
	}
	const float theta = block_c.arc_offset + float(coordinates.x) * block_c.arc_size / float(grid_points.x);
	return float3(half_size.x * cos(theta), 0.0, half_size.z * -sin(theta));
}

//--- Stepped_angles

//tfx__permute_index
uint tfx_permute_index(uint index, uint length, uint seed) {
	uint mask = length - 1;
	mask |= mask >> 1;
	mask |= mask >> 2;
	mask |= mask >> 4;
	mask |= mask >> 8;
	mask |= mask >> 16;
	do {
		index ^= seed;
		index *= 0xe170893du;
		index ^= seed >> 16;
		index ^= (index & mask) >> 4;
		index ^= seed >> 8;
		index *= 0x0929eb3fu;
		index ^= seed >> 23;
		index ^= (index & mask) >> 1;
		index *= 1u | seed >> 27;
		index *= 0x6935fa69u;
		index ^= (index & mask) >> 11;
		index *= 0x74dcb303u;
		index ^= (index & mask) >> 2;
		index *= 0x9e501cc3u;
		index ^= (index & mask) >> 2;
		index *= 0xc860a3dfu;
		index &= mask;
		index ^= index >> 5;
	} while (index >= length);
	return (index + seed) % length;
}

//tfx__angle_step_span, start in x and step in y
float2 tfx_angle_step_span(float range, float centre, uint divisions) {
	divisions = max(divisions, 1u);
	const bool full_circle = range >= tfx_two_pi - 0.001;
	const float step = full_circle ? range / float(divisions) : (divisions > 1 ? range / float(divisions - 1) : 0.0);
	const float start = full_circle || divisions == 1 ? centre : centre - range * 0.5;
	return float2(start, step);
}

//tfx__angle_step_division
uint tfx_angle_step_division(uint distribution, uint divisions, uint ordinal, uint seed) {
	divisions = max(divisions, 1u);
	if (divisions == 1) {
		return 0;
	}
	const uint period = distribution == tfx_step_ping_pong ? (divisions - 1) * 2 : divisions;
	const uint position = ordinal % period;
	if (distribution == tfx_step_ping_pong) {
		return position < divisions ? position : period - position;
	}
	if (distribution == tfx_step_shuffled) {
		return tfx_permute_index(position, divisions, seed ^ ((ordinal / period) * 0x9E3779B9u));
	}
	return position;
}

//tfx__generate_stepped_direction
float3 tfx_generate_stepped_direction(tfx_gpu_spawn_block_e block_e, tfx_gpu_spawn_run run, uint uid, uint spawn_index, float3 direction) {
	const uint step_flags = (block_e.step_settings >> 4) & 0xFu;
	const uint divisions = max(block_e.step_divisions & 0xFFFFu, 1u);
	const uint ordinal = ((step_flags & tfx_step_restart_each_spawn) != 0 ? 0 : run.spawn_ordinal) + (spawn_index - run.first_spawn);
	const uint division = tfx_angle_step_division(block_e.step_settings & 3u, divisions, ordinal, block_e.step_seed);
	const float3 axis = block_e.emission_fan_axis;
	const float half_range = block_e.emission_range * 0.5;
	if ((step_flags & tfx_step_cap) != 0) {
		const float cap_height_step = (divisions > 1 ? 1.0 - cos(half_range) : 0.0) / float(divisions);
		const float cos_tilt = 1.0 - cap_height_step * (float(division) + 0.5);
		const float sin_tilt = sqrt(max(1.0 - cos_tilt * cos_tilt, 0.0));
		const float angle = float(division) * tfx_spawn_golden_angle;
		const float3 radial = axis * cos(angle) + cross(direction, axis) * sin(angle);
		float3 stepped = direction * cos_tilt + radial * sin_tilt;
		const float jitter_cone = block_e.emission_step_jitter * 0.5 * sqrt(tfx_two_pi * cap_height_step);
		if (jitter_cone != 0.0) {
			const float z = 1.0 - (1.0 - cos(jitter_cone)) * tfx_hash_unit(uid, tfx_spawn_axis_cone_z);
			const float phi = tfx_two_pi * tfx_hash_unit(uid, tfx_spawn_axis_cone_phi);
			stepped = tfx_vector_in_cone(tfx_normalize_fast(stepped), z, phi);
		}
		return stepped;
	}
	const bool ring = (step_flags & tfx_step_ring) != 0;
	const float2 span = tfx_angle_step_span(ring ? tfx_two_pi : block_e.emission_range, 0.0, divisions);
	float angle = span.x + span.y * float(division);
	const float half_jitter = span.y * block_e.emission_step_jitter * 0.5;
	if (half_jitter > 0.0) {
		angle += (2.0 * tfx_hash_unit(uid, tfx_spawn_axis_emission_jitter) - 1.0) * half_jitter;
	}
	if (ring) {
		const float3 radial = axis * cos(angle) + cross(direction, axis) * sin(angle);
		return direction * cos(half_range) + radial * sin(half_range);
	}
	return direction * cos(angle) + cross(axis, direction) * sin(angle);
}

//tfx__generate_stepped_roll
float tfx_generate_stepped_roll(tfx_gpu_spawn_block_b block_b, tfx_gpu_spawn_block_e block_e, tfx_gpu_spawn_run run, uint uid, uint spawn_index) {
	const uint step_flags = (block_e.step_settings >> 8) & 0xFu;
	const uint divisions = max(block_e.step_divisions >> 16, 1u);
	const uint ordinal = ((step_flags & tfx_step_restart_each_spawn) != 0 ? 0 : run.spawn_ordinal) + (spawn_index - run.first_spawn);
	const uint division = tfx_angle_step_division((block_e.step_settings >> 2) & 3u, divisions, ordinal, block_e.step_seed);
	const float range = block_b.angle_offsets.z;
	const float centre = range >= tfx_two_pi - 0.001 ? 0.0 : range * 0.5;
	const float2 span = tfx_angle_step_span(range, centre, divisions);
	float angle = span.x + span.y * float(division);
	const float half_jitter = span.y * block_e.roll_step_jitter * 0.5;
	if (half_jitter > 0.0) {
		angle += (2.0 * tfx_hash_unit(uid, tfx_spawn_axis_roll_jitter) - 1.0) * half_jitter;
	}
	return angle;
}

//--- Spawn_shapes

//tfx__generate_shape_offset
float3 tfx_generate_shape_offset(tfx_gpu_spawn_block_a block_a, tfx_gpu_spawn_block_c block_c, tfx_gpu_spawn_block_d block_d, tfx_gpu_spawn_block_e block_e, uint uid, uint spawn_index, out float3 face_normal) {
	const float3 emitter_size = block_d.emitter_size;
	const float3 half_size = emitter_size * 0.5;
	const bool fill_area = (block_a.flags & tfx_spawn_fill_area) != 0;
	face_normal = float3(0.0, 0.0, 0.0);
	if ((block_a.flags & tfx_spawn_grid) != 0) {
		return tfx_generate_grid_offset(block_a, block_c, block_d, block_e, uid, spawn_index, face_normal);
	}
	float unit_u = tfx_hash_unit(uid, tfx_spawn_axis_shape_u);
	float unit_v = tfx_hash_unit(uid, tfx_spawn_axis_shape_v);
	float unit_w = tfx_hash_unit(uid, tfx_spawn_axis_shape_w);
	if (block_d.shape == tfx_emission_line) {
		return float3(0.0, unit_u * emitter_size.y, 0.0);
	}
	if (block_d.shape == tfx_emission_area) {
		const float3 inside = float3(-half_size.x + unit_u * emitter_size.x, -half_size.y + unit_v * emitter_size.y, -half_size.z + unit_w * emitter_size.z);
		if (fill_area) {
			return inside;
		}
		const uint sides = (block_a.flags & tfx_spawn_open_ends) != 0 ? 4u : 6u;
		const uint side = uint(tfx_hash_unit(uid, tfx_spawn_axis_shape_side) * float(sides));
		if (side == 0) { face_normal.x = -1.0; return float3(-half_size.x, inside.y, inside.z); }
		if (side == 1) { face_normal.x = 1.0; return float3(half_size.x, inside.y, inside.z); }
		if (side == 2) { face_normal.y = -1.0; return float3(inside.x, -half_size.y, inside.z); }
		if (side == 3) { face_normal.y = 1.0; return float3(inside.x, half_size.y, inside.z); }
		if (side == 4) { face_normal.z = 1.0; return float3(inside.x, inside.y, half_size.z); }
		face_normal.z = -1.0;
		return float3(inside.x, inside.y, -half_size.z);
	}
	if (block_d.shape == tfx_emission_ellipse) {
		if ((block_a.flags & tfx_spawn_uniform_distribution) != 0) {
			const uint sequence_index = block_a.uid_base + spawn_index + 1;
			unit_u = tfx_shifted_sequence(sequence_index, 2, block_a.uid_base, tfx_spawn_axis_sequence_theta);
			unit_v = tfx_shifted_sequence(sequence_index, 3, block_a.uid_base, tfx_spawn_axis_sequence_phi);
			unit_w = tfx_shifted_sequence(sequence_index, 5, block_a.uid_base, tfx_spawn_axis_sequence_radius);
		}
		const float theta = unit_u * tfx_two_pi;
		const float cos_phi = block_c.arc_size + unit_v * (block_c.arc_offset - block_c.arc_size);
		const float radius = fill_area ? pow(unit_w, 1.0 / 3.0) : 1.0;
		const float sin_phi = sqrt(max(0.0, 1.0 - cos_phi * cos_phi));
		return float3(half_size.x * radius * sin_phi * cos(theta), half_size.y * radius * cos_phi, half_size.z * radius * sin_phi * sin(theta));
	}
	if (block_d.shape == tfx_emission_disc) {
		if ((block_a.flags & tfx_spawn_uniform_distribution) != 0) {
			const uint sequence_index = block_a.uid_base + spawn_index + 1;
			unit_u = tfx_shifted_sequence(sequence_index, 2, block_a.uid_base, tfx_spawn_axis_sequence_theta);
			unit_v = tfx_shifted_sequence(sequence_index, 3, block_a.uid_base, tfx_spawn_axis_sequence_radius);
		}
		const float theta = block_c.arc_offset + unit_u * block_c.arc_size;
		const float radius = fill_area ? sqrt(unit_v) : 1.0;
		return float3(half_size.x * radius * cos(theta), 0.0, half_size.z * radius * -sin(theta));
	}
	if (block_d.shape == tfx_emission_cylinder) {
		if (fill_area) {
			const float radius = sqrt(unit_u);
			const float angle = unit_v * tfx_two_pi;
			return float3(half_size.x * radius * cos(angle), unit_w * emitter_size.y, half_size.z * radius * sin(angle));
		}
		const float theta = unit_u * block_c.arc_size + block_c.arc_offset;
		return float3(cos(theta) * half_size.x, unit_v * emitter_size.y, -sin(theta) * half_size.z);
	}
	return float3(0.0, 0.0, 0.0);
}

//tfx__normalize_vec3, exact rather than fast
float3 tfx_normalize_exact(float3 v) {
	const float length = sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
	return length > 0.0 ? v / length : v;
}

//tfx__ellipse_surface_normal and tfx__cylinder_surface_normal (y = 0, height = 1)
float3 tfx_ellipse_surface_normal(float3 position, float3 half_size) {
	const float3 gradient = 2.0 * position / (half_size * half_size);
	const float length = 1.0 / tfx_quake_inverse_sqrt(dot(gradient, gradient));
	return gradient / length;
}

//tfx__tilt_surface_normal
float3 tfx_tilt_surface_normal(float3 normal, float cos_pitch, float sin_pitch, float cos_yaw, float sin_yaw) {
	const float3 forward = tfx_normalize_exact(normal);
	const float3 reference_up = abs(forward.y) > 0.999 ? float3(0.0, 0.0, 1.0) : float3(0.0, 1.0, 0.0);
	const float3 right = tfx_normalize_exact(cross(reference_up, forward));
	const float3 up = cross(forward, right);
	return forward * (cos_pitch * cos_yaw) + up * sin_pitch - right * (cos_pitch * sin_yaw);
}

//tfx__generate_shape_direction
float3 tfx_generate_shape_direction(tfx_gpu_spawn_block_a block_a, tfx_gpu_spawn_block_c block_c, tfx_gpu_spawn_block_d block_d, float3 spawn_offset, float3 shape_position, float3 shape_size, uint spawn_index, float3 face_normal) {
	const uint mode = block_d.emission_direction_mode;
	const float3 radial = spawn_offset.x == 0.0 && spawn_offset.y == 0.0 && spawn_offset.z == 0.0 ? shape_size : spawn_offset;
	float3 to_handle = float3(0.0, 1.0, 0.0);
	if (mode == tfx_direction_outwards) {
		to_handle = tfx_normalize_exact(radial);
	} else if (mode == tfx_direction_inwards) {
		to_handle = tfx_normalize_exact(-radial);
	} else if (mode == tfx_direction_bothways) {
		to_handle = tfx_normalize_exact(((block_c.spawn_ordinal + spawn_index) & 1) != 0 ? radial : -radial);
	} else if (mode == tfx_direction_surface) {
		if (block_d.shape == tfx_emission_ellipse) {
			to_handle = tfx_ellipse_surface_normal(shape_position, shape_size * 0.5);
		} else if (block_d.shape == tfx_emission_cylinder) {
			const float3 normal = tfx_ellipse_surface_normal(float3(shape_position.x, 0.0, shape_position.z), float3(shape_size.x * 0.5, 1.0, shape_size.z * 0.5));
			to_handle = float3(normal.x, 0.0, normal.z);
		} else if (block_d.shape == tfx_emission_area && (block_a.flags & tfx_spawn_fill_area) == 0) {
			to_handle = face_normal;
		}
	}
	if ((block_a.flags & tfx_spawn_surface_tilt) != 0) {
		const float3 tilted = tfx_tilt_surface_normal(to_handle, block_d.emission_rotation.x, block_d.emission_rotation.y, block_d.emission_rotation.z, block_d.emission_rotation.w);
		return tfx_rotate_vector(tilted, block_d.shape_rotation);
	}
	return tfx_rotate_vector(to_handle, block_d.emission_rotation);
}

//--- Generate_spawn

//tfx__generate_gpu_spawn
tfx_generated_spawn tfx_generate_spawn(tfx_gpu_spawn_block_a block_a, tfx_gpu_spawn_block_b block_b, tfx_gpu_spawn_block_c block_c, tfx_gpu_spawn_block_d block_d, tfx_gpu_spawn_block_e block_e, tfx_gpu_spawn_run run, tfx_gpu_spawn_multipliers multipliers, bool has_multipliers, uint spawn_index) {
	const uint flags = block_a.flags;
	const bool relative = (flags & tfx_spawn_relative) != 0;
	const bool rotate_from_location = !relative && (run.flags & tfx_spawn_run_rotated) != 0;
	tfx_generated_spawn spawn;
	spawn.uid = tfx_seedgen(block_a.uid_base + spawn_index);
	const uint uid = spawn.uid;
	//Spread over the tick in chronological order (oldest first), matching the CPU spawners
	const float index_in_run = float(spawn_index - run.first_spawn);
	const float spawn_tween = block_c.spawn_step_size < 0.0
		? index_in_run / float(run.count)
		: saturate(block_c.spawn_tween + index_in_run * block_c.spawn_step_size);
	spawn.age = block_b.frame_length * (1.0 - spawn_tween);

	spawn.inv_max_age = 1.0 / max(block_b.life + tfx_hash_unit(uid, tfx_spawn_axis_life) * block_b.life_variation, 1.0);
	if (has_multipliers && (run.flags & tfx_spawn_run_scale_life) != 0) {
		spawn.inv_max_age = min(spawn.inv_max_age * multipliers.inverse_life, block_b.inverse_frame_length);
	}

	float3 anchor = float3(0.0, 0.0, 0.0);
	if (!relative) {
		anchor = run.captured_position + (run.position - run.captured_position) * spawn_tween;
	}
	float3 splat = float3(0.0, 0.0, 0.0);
	if (block_a.splatter != 0.0) {
		//Uniform in the ball, the same distribution as the CPU's rejection sampling without the loop
		const float z = 1.0 - 2.0 * tfx_hash_unit(uid, tfx_spawn_axis_splatter_z);
		const float phi = tfx_two_pi * tfx_hash_unit(uid, tfx_spawn_axis_splatter_phi);
		const float radius = pow(tfx_hash_unit(uid, tfx_spawn_axis_splatter_radius), 1.0 / 3.0) * block_a.splatter;
		const float ring = sqrt(max(1.0 - z * z, 0.0)) * radius;
		splat = float3(ring * cos(phi), ring * sin(phi), z * radius);
		if (has_multipliers) {
			splat = splat * multipliers.splatter;
		}
	}
	float4 location_rotation = float4(0.0, 0.0, 0.0, 1.0);
	if (rotate_from_location) {
		location_rotation = tfx_unpack16bit_quaternion(run.packed_rotation);
	}

	float3 direction;
	if ((flags & tfx_spawn_shape) == 0) {
		spawn.position = relative ? float3(0.0, 0.0, 0.0) : anchor + block_a.handle;
		if (block_a.splatter != 0.0) {
			spawn.position += relative ? splat : splat * block_b.overall_scale;
		}
		direction = block_a.emission_direction;
	} else {
		float3 face_normal;
		float3 local_offset = tfx_generate_shape_offset(block_a, block_c, block_d, block_e, uid, spawn_index, face_normal);
		float3 shape_size = block_d.emitter_size;
		if (has_multipliers) {
			const float3 shape_scale = float3(multipliers.emitter_width, multipliers.emitter_height, multipliers.emitter_depth);
			local_offset = local_offset * shape_scale;
			shape_size = shape_size * shape_scale;
		}
		const float3 shape_position = local_offset + splat;
		const float3 spawn_offset = shape_position + block_d.local_handle;
		if (relative) {
			spawn.position = shape_position;
		} else {
			float4 shape_rotation = block_d.shape_rotation;
			if (rotate_from_location) {
				shape_rotation = (run.flags & tfx_spawn_run_has_endpoints) != 0
					? tfx_multiply_quaternions(shape_rotation, location_rotation)
					: tfx_multiply_quaternions(location_rotation, shape_rotation);
			}
			spawn.position = anchor + tfx_rotate_vector(spawn_offset, shape_rotation) * block_b.overall_scale;
		}
		direction = tfx_generate_shape_direction(block_a, block_c, block_d, spawn_offset, shape_position, shape_size, spawn_index, face_normal);
	}
	if ((flags & tfx_spawn_stepped_emission) != 0) {
		direction = tfx_generate_stepped_direction(block_e, run, uid, spawn_index, direction);
	}
	if ((flags & tfx_spawn_emission_cone) != 0) {
		const float z = 1.0 - (1.0 - block_a.emission_cone_cosine) * tfx_hash_unit(uid, tfx_spawn_axis_cone_z);
		const float phi = tfx_two_pi * tfx_hash_unit(uid, tfx_spawn_axis_cone_phi);
		direction = tfx_vector_in_cone(direction, z, phi);
	}
	direction = tfx_normalize_fast(direction);
	if (rotate_from_location) {
		direction = tfx_rotate_vector(direction, location_rotation);
	}
	spawn.velocity_normal = tfx_pack10bit_unsigned(direction);

	spawn.base_weight = 0.0;
	if (block_b.weight != 0.0) {
		spawn.base_weight = block_b.weight;
		if (block_b.weight_variation > 0.0) {
			spawn.base_weight += (2.0 * tfx_hash_unit(uid, tfx_spawn_axis_weight) - 1.0) * block_b.weight_variation;
		}
	}

	const float random_width = tfx_hash_unit(uid, tfx_spawn_axis_width) * block_b.size_variation.x;
	const float random_height = (flags & tfx_spawn_base_uniform_size) != 0 ? random_width : tfx_hash_unit(uid, tfx_spawn_axis_height) * block_b.size_variation.y;
	spawn.base_size = float2(random_width + block_b.size.x, random_height + block_b.size.y);

	spawn.base_roll_spin = (2.0 * tfx_hash_unit(uid, tfx_spawn_axis_roll_spin) - 1.0) * block_c.roll_spin_variation + block_c.roll_spin;
	spawn.base_pitch_spin = 0.0;
	spawn.base_yaw_spin = 0.0;
	if ((flags & tfx_spawn_spin_pitch_and_yaw) != 0) {
		spawn.base_yaw_spin = (2.0 * tfx_hash_unit(uid, tfx_spawn_axis_yaw_spin) - 1.0) * block_c.yaw_spin_variation + block_c.yaw_spin;
		spawn.base_pitch_spin = (2.0 * tfx_hash_unit(uid, tfx_spawn_axis_pitch_spin) - 1.0) * block_c.pitch_spin_variation + block_c.pitch_spin;
		float3 offsets;
		offsets.x = (flags & tfx_spawn_specify_pitch) != 0 ? block_b.angle_offsets.x : tfx_hash_unit(uid, tfx_spawn_axis_pitch_offset) * block_b.angle_offsets.x;
		offsets.y = (flags & tfx_spawn_specify_yaw) != 0 ? block_b.angle_offsets.y : tfx_hash_unit(uid, tfx_spawn_axis_yaw_offset) * block_b.angle_offsets.y;
		offsets.z = (flags & tfx_spawn_specify_roll) != 0 ? block_b.angle_offsets.z : tfx_hash_unit(uid, tfx_spawn_axis_roll_offset) * block_b.angle_offsets.z;
		if (rotate_from_location && (flags & tfx_spawn_relative_angle) != 0) {
			//The shader composes conj(emitter) * particle, and the location sits in front of the emitter
			const float4 inverse_rotation = float4(-location_rotation.xyz, location_rotation.w);
			offsets = tfx_quaternion_to_spin_euler(tfx_multiply_quaternions(inverse_rotation, tfx_spin_euler_to_quaternion(offsets)));
		}
		spawn.rotation_offsets = tfx_pack10bit_unsigned(offsets * (1.0 / tfx_two_pi));
	} else {
		float roll = (flags & tfx_spawn_specify_roll) != 0 ? block_b.angle_offsets.z : tfx_hash_unit(uid, tfx_spawn_axis_roll_offset) * block_b.angle_offsets.z;
		if ((flags & tfx_spawn_stepped_roll) != 0) {
			roll = tfx_generate_stepped_roll(block_b, block_e, run, uid, spawn_index);
		}
		if (rotate_from_location && (flags & tfx_spawn_relative_angle) != 0) {
			roll += run.location_roll;
		}
		spawn.rotation_offsets = asuint(roll);
	}

	spawn.base_velocity = block_b.velocity;
	spawn.intensity_factor = 1.0;
	spawn.noise_offset = float3(0.0, 0.0, 0.0);
	if ((flags & tfx_spawn_noise_offsets) != 0) {
		spawn.noise_offset.x = tfx_hash_unit(uid, tfx_spawn_axis_noise_x) * block_c.noise_offset_variation + block_c.noise_shared_offset + block_a.noise_step_offset.x;
		spawn.noise_offset.y = tfx_hash_unit(uid, tfx_spawn_axis_noise_y) * block_c.noise_offset_variation + block_c.noise_shared_offset + block_a.noise_step_offset.y;
		spawn.noise_offset.z = tfx_hash_unit(uid, tfx_spawn_axis_noise_z) * block_c.noise_offset_variation + block_c.noise_shared_offset + block_a.noise_step_offset.z;
	}
	if (has_multipliers) {
		spawn.base_size.x *= multipliers.particle_width;
		spawn.base_size.y *= multipliers.particle_height;
		spawn.base_velocity *= multipliers.velocity;
		spawn.base_roll_spin *= multipliers.spin;
		spawn.base_pitch_spin *= multipliers.spin;
		spawn.base_yaw_spin *= multipliers.spin;
		spawn.intensity_factor *= multipliers.intensity;
		spawn.base_weight *= multipliers.weight;
		if ((flags & tfx_spawn_noise_offsets) != 0) {
			spawn.noise_offset += multipliers.noise_offset;
		}
	}

	spawn.velocity = float3(0.0, 0.0, 0.0);
	if (block_c.spawn_impulse != 0.0 || block_c.spawn_impulse_variation != 0.0) {
		const float impulse = (block_c.spawn_impulse + tfx_white_unit(uid, tfx_spawn_impulse_hash_axis) * block_c.spawn_impulse_variation) * spawn.base_velocity;
		spawn.velocity = tfx_unpack10bit(spawn.velocity_normal) * impulse;
	}

	spawn.image_frame = (flags & tfx_spawn_random_start_frame) != 0 ? tfx_hash_unit(uid, tfx_spawn_axis_start_frame) * block_b.animation_frames : block_c.start_frame;
	spawn.random_color = (flags & tfx_spawn_random_color) != 0 ? tfx_hash_unit(uid, tfx_spawn_axis_random_color) : 0.0;
	spawn.spawn_location = run.local_id;
	spawn.noise_resolution = (flags & tfx_spawn_noise_resolution) != 0 ? block_a.noise_resolution : 0.0;
	spawn.user_value = run.user_data;
	spawn.user_flags = 0;
	return spawn;
}

//--- Buffer_access

//Every buffer access the kernel makes, so a port to another binding model replaces only these and the kernel's resource declarations
//Rows are relative to their own array and each accessor adds that array's base from the push constants, as tfx_GetGPUParticleFrame lays them out

//---- The pool, by pool slot

TFX_BINDLESS_ACCESS tfx_gpu_particle_hot tfx_load_hot(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.hot_buffer_index].Load<tfx_gpu_particle_hot>(slot * tfx_hot_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_pool.Load<tfx_gpu_particle_hot>(slot * tfx_hot_row_bytes);
	default: return hot_buffers[push.hot_buffer_index][slot];
	}
}

TFX_BINDLESS_ACCESS void tfx_store_hot(tfx_gpu_particle_push push, uint slot, tfx_gpu_particle_hot hot) {
	__target_switch {
	case metal: tfx_metal_buffers.buffers[push.hot_buffer_index].Store<tfx_gpu_particle_hot>(slot * tfx_hot_row_bytes, hot);
	TFX_FIXED_CASES tfx_fixed_pool.Store<tfx_gpu_particle_hot>(slot * tfx_hot_row_bytes, hot);
	default: hot_buffers[push.hot_buffer_index][slot] = hot;
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_cold tfx_load_cold(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.cold_buffer_index].Load<tfx_gpu_particle_cold>((push.cold_base + slot) * tfx_cold_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_pool.Load<tfx_gpu_particle_cold>((push.cold_base + slot) * tfx_cold_row_bytes);
	default: return cold_buffers[push.cold_buffer_index][push.cold_base + slot];
	}
}

//Optional draw fields loaded inside their dispatch flag branches so they don't stay live in registers across the simulation loop
TFX_BINDLESS_ACCESS float tfx_load_cold_random_color(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return asfloat(tfx_metal_buffers.buffers[push.cold_buffer_index].Load((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_random_color_offset));
	TFX_FIXED_CASES return asfloat(tfx_fixed_pool.Load((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_random_color_offset));
	default: return cold_buffers[push.cold_buffer_index][push.cold_base + slot].random_color;
	}
}

TFX_BINDLESS_ACCESS float tfx_load_cold_roll_spin(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return asfloat(tfx_metal_buffers.buffers[push.cold_buffer_index].Load((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_spin_offset));
	TFX_FIXED_CASES return asfloat(tfx_fixed_pool.Load((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_spin_offset));
	default: return cold_buffers[push.cold_buffer_index][push.cold_base + slot].base_roll_spin;
	}
}

TFX_BINDLESS_ACCESS float3 tfx_load_cold_spin_3d(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return asfloat(tfx_metal_buffers.buffers[push.cold_buffer_index].Load3((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_spin_offset));
	TFX_FIXED_CASES return asfloat(tfx_fixed_pool.Load3((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_spin_offset));
	default: {
		const uint row = push.cold_base + slot;
		return float3(cold_buffers[push.cold_buffer_index][row].base_roll_spin,
		              cold_buffers[push.cold_buffer_index][row].base_pitch_spin,
		              cold_buffers[push.cold_buffer_index][row].base_yaw_spin);
	}
	}
}

TFX_BINDLESS_ACCESS float tfx_load_cold_image_start_frame(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return asfloat(tfx_metal_buffers.buffers[push.cold_buffer_index].Load((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_image_start_frame_offset));
	TFX_FIXED_CASES return asfloat(tfx_fixed_pool.Load((push.cold_base + slot) * tfx_cold_row_bytes + tfx_cold_image_start_frame_offset));
	default: return cold_buffers[push.cold_buffer_index][push.cold_base + slot].image_start_frame;
	}
}

TFX_BINDLESS_ACCESS void tfx_store_cold(tfx_gpu_particle_push push, uint slot, tfx_gpu_particle_cold cold) {
	__target_switch {
	case metal: tfx_metal_buffers.buffers[push.cold_buffer_index].Store<tfx_gpu_particle_cold>((push.cold_base + slot) * tfx_cold_row_bytes, cold);
	TFX_FIXED_CASES tfx_fixed_pool.Store<tfx_gpu_particle_cold>((push.cold_base + slot) * tfx_cold_row_bytes, cold);
	default: cold_buffers[push.cold_buffer_index][push.cold_base + slot] = cold;
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_noise tfx_load_noise(tfx_gpu_particle_push push, uint slot) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.noise_buffer_index].Load<tfx_gpu_particle_noise>((push.noise_base + slot) * tfx_noise_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_pool.Load<tfx_gpu_particle_noise>((push.noise_base + slot) * tfx_noise_row_bytes);
	default: return noise_buffers[push.noise_buffer_index][push.noise_base + slot];
	}
}

TFX_BINDLESS_ACCESS void tfx_store_noise(tfx_gpu_particle_push push, uint slot, tfx_gpu_particle_noise noise) {
	__target_switch {
	case metal: tfx_metal_buffers.buffers[push.noise_buffer_index].Store<tfx_gpu_particle_noise>((push.noise_base + slot) * tfx_noise_row_bytes, noise);
	TFX_FIXED_CASES tfx_fixed_pool.Store<tfx_gpu_particle_noise>((push.noise_base + slot) * tfx_noise_row_bytes, noise);
	default: noise_buffers[push.noise_buffer_index][push.noise_base + slot] = noise;
	}
}

//---- The instance buffer, shared with the CPU instances

TFX_BINDLESS_ACCESS void tfx_store_instance(tfx_gpu_particle_push push, uint index, tfx_instance instance) {
	__target_switch {
	case metal: tfx_metal_buffers.buffers[push.instance_buffer_index].Store<tfx_instance>(index * tfx_instance_row_bytes, instance);
	TFX_FIXED_CASES tfx_fixed_instances.Store<tfx_instance>(index * tfx_instance_row_bytes, instance);
	default: instance_buffers[push.instance_buffer_index][index] = instance;
	}
}

//---- The frame's arrays from tfx_GetGPUParticleFrame

TFX_BINDLESS_ACCESS tfx_gpu_particle_dispatch tfx_load_dispatch(tfx_gpu_particle_push push, uint index) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.dispatch_buffer_index].Load<tfx_gpu_particle_dispatch>(index * tfx_dispatch_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_dispatch>(index * tfx_dispatch_row_bytes);
	default: return dispatch_buffers[push.dispatch_buffer_index][index];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_tick tfx_load_tick(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_particle_tick>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_tick>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return tick_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_force tfx_load_force(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_particle_force>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_force>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return force_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_vortex_fluctuation tfx_load_fluctuation(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_particle_vortex_fluctuation>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_vortex_fluctuation>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return fluctuation_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_location tfx_load_location(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.location_buffer_index].Load<tfx_gpu_spawn_location>((push.location_base + row) * tfx_location_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_location>((push.location_base + row) * tfx_location_row_bytes);
	default: return location_buffers[push.location_buffer_index][push.location_base + row];
	}
}

//A CPU spawned particle's row, loaded a part at a time so a ring without noise never reads the noise
TFX_BINDLESS_ACCESS tfx_gpu_particle_hot tfx_load_spawn_hot(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.spawn_buffer_index].Load<tfx_gpu_particle_hot>((push.spawn_base + row) * tfx_spawn_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_hot>((push.spawn_base + row) * tfx_spawn_row_bytes);
	default: return spawn_buffers[push.spawn_buffer_index][push.spawn_base + row].hot;
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_cold tfx_load_spawn_cold(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.spawn_buffer_index].Load<tfx_gpu_particle_cold>((push.spawn_base + row) * tfx_spawn_row_bytes + tfx_spawn_cold_offset);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_cold>((push.spawn_base + row) * tfx_spawn_row_bytes + tfx_spawn_cold_offset);
	default: return spawn_buffers[push.spawn_buffer_index][push.spawn_base + row].cold;
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_particle_noise tfx_load_spawn_noise(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.spawn_buffer_index].Load<tfx_gpu_particle_noise>((push.spawn_base + row) * tfx_spawn_row_bytes + tfx_spawn_noise_offset);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_particle_noise>((push.spawn_base + row) * tfx_spawn_row_bytes + tfx_spawn_noise_offset);
	default: return spawn_buffers[push.spawn_buffer_index][push.spawn_base + row].noise;
	}
}

//---- A generated tick's spawn block, its runs and multipliers, rows of the tick array

TFX_BINDLESS_ACCESS tfx_gpu_spawn_block_a tfx_load_spawn_block_a(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_block_a>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_block_a>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_block_a_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_block_b tfx_load_spawn_block_b(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_block_b>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_block_b>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_block_b_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_block_c tfx_load_spawn_block_c(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_block_c>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_block_c>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_block_c_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_block_d tfx_load_spawn_block_d(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_block_d>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_block_d>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_block_d_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_block_e tfx_load_spawn_block_e(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_block_e>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_block_e>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_block_e_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_run tfx_load_spawn_run(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_run>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_run>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_run_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

//Just the field the run search compares, so each step loads 4 bytes rather than the whole run
TFX_BINDLESS_ACCESS uint tfx_load_spawn_run_first_spawn(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load((push.tick_base + row) * tfx_tick_row_bytes + tfx_spawn_run_first_spawn_offset);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<uint>((push.tick_base + row) * tfx_tick_row_bytes + tfx_spawn_run_first_spawn_offset);
	default: return spawn_run_buffers[push.tick_buffer_index][push.tick_base + row].first_spawn;
	}
}

TFX_BINDLESS_ACCESS tfx_gpu_spawn_multipliers tfx_load_spawn_multipliers(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.tick_buffer_index].Load<tfx_gpu_spawn_multipliers>((push.tick_base + row) * tfx_tick_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_upload.Load<tfx_gpu_spawn_multipliers>((push.tick_base + row) * tfx_tick_row_bytes);
	default: return spawn_multipliers_buffers[push.tick_buffer_index][push.tick_base + row];
	}
}

//---- The graph lookups from tfx_GetGPUGraphLookupsBuffer

TFX_BINDLESS_ACCESS tfx_gpu_graph_data tfx_load_graph(tfx_gpu_particle_push push, uint row) {
	__target_switch {
	case metal: return tfx_metal_buffers.buffers[push.graph_buffer_index].Load<tfx_gpu_graph_data>(row * tfx_graph_row_bytes);
	TFX_FIXED_CASES return tfx_fixed_graphs.Load<tfx_gpu_graph_data>(row * tfx_graph_row_bytes);
	default: return graph_buffers[push.graph_buffer_index][row];
	}
}

//--- Kernel_constants

static const uint tfx_group_size = 256;

//Each particle emitter's graphs sit in emitter graph list order from its graph_offset, see tfx__update_library_compute_nodes
static const uint tfx_graph_intensity = 0;
static const uint tfx_graph_alpha_sharpness = 1;
static const uint tfx_graph_curved_alpha = 2;
static const uint tfx_graph_gradient_mapper = 3;
static const uint tfx_graph_velocity = 4;
static const uint tfx_graph_width = 5;
static const uint tfx_graph_height = 6;
static const uint tfx_graph_weight = 7;
static const uint tfx_graph_pitch_spin = 8;
static const uint tfx_graph_yaw_spin = 9;
static const uint tfx_graph_roll_spin = 10;
static const uint tfx_graph_stretch = 11;
static const uint tfx_graph_velocity_turbulance = 12;
static const uint tfx_graph_noise_resolution = 13;
static const uint tfx_graph_motion_randomness = 14;
static const uint tfx_graph_hue = 19;

//tfx_gpu_particle_dispatch_flag_bits
static const uint tfx_dispatch_capture = 1 << 0;
static const uint tfx_dispatch_align_emission = 1 << 1;
static const uint tfx_dispatch_align_emitter = 1 << 2;
static const uint tfx_dispatch_random_color = 1 << 3;
static const uint tfx_dispatch_lifetime_uniform_size = 1 << 4;
static const uint tfx_dispatch_base_uniform_size = 1 << 5;
static const uint tfx_dispatch_do_not_render = 1 << 6;
static const uint tfx_dispatch_spin_roll = 1 << 7;
static const uint tfx_dispatch_spin_3d = 1 << 8;
static const uint tfx_dispatch_spin_pitch_and_yaw = 1 << 9;
static const uint tfx_dispatch_relative_angle = 1 << 10;
static const uint tfx_dispatch_play_once = 1 << 11;
static const uint tfx_dispatch_reverse_animation = 1 << 12;
static const uint tfx_dispatch_drag_variation = 1 << 13;
static const uint tfx_dispatch_relative_location = 1 << 14;
static const uint tfx_dispatch_location_rotation = 1 << 16;
static const uint tfx_dispatch_align_rotated_emission = 1 << 17;
static const uint tfx_dispatch_noise = 1 << 18;
static const uint tfx_dispatch_noise_algorithm_shift = 19;
static const uint tfx_dispatch_noise_anisotropic = 1 << 22;
static const uint tfx_dispatch_location_forces = 1 << 23;
static const uint tfx_dispatch_location_forces_rotation = 1 << 24;
static const uint tfx_dispatch_hue = 1 << 25;
static const uint tfx_dispatch_prealign_vector = 1 << 26;
static const uint tfx_dispatch_wrap_to_area = 1 << 27;

//The noise algorithm bits, tfx_noise_type - tfxWhiteNoise
static const uint tfx_noise_white = 0;
static const uint tfx_noise_simplex = 1;
static const uint tfx_noise_curl = 2;
static const uint tfx_noise_value = 3;

//tfx_gpu_particle_flag_bits
static const uint tfx_particle_remove = 1 << 0;
static const uint tfx_particle_skip_capture = 1 << 1;
//tfxGPU_PARTICLE_USER_FLAGS_SHIFT and _MASK: the host's own per particle state, which the library never reads
static const uint tfx_particle_user_flags_shift = 16;
static const uint tfx_particle_user_flags_mask = 0xFFFF0000u;

//tfx_gpu_particle_tick_flag_bits and packed global force fields on tick.force_count / tick.flags
static const uint tfx_tick_generated = 1 << 0;
static const uint tfx_tick_wrap_box = 1 << 1;
static const uint tfx_tick_emitter_force_count_mask = 0xFFFFu;
static const uint tfx_tick_global_force_count_shift = 16;
static const uint tfx_tick_global_force_offset_shift = 8;

//tfx_gpu_particle_force_type in type_flags & tfx_force_type_mask, tfx_gpu_particle_force_flag_bits above it
static const uint tfx_force_type_mask = 0xFF;
static const uint tfx_force_wind = 0;
static const uint tfx_force_attract = 1;
static const uint tfx_force_vortex = 2;
static const uint tfx_force_shockwave = 3;
static const uint tfx_force_noise = 4;
static const uint tfx_force_profile_bezier = 1 << 8;
static const uint tfx_force_bounded = 1 << 9;
static const uint tfx_force_fluctuating = 1 << 10;
static const uint tfx_force_at_location = 1 << 11;
static const uint tfx_force_location_delay = 1 << 12;

//Must match tfxDRAG_VARIATION_HASH_AXIS or the drag drawn here won't be the one the CPU draws for the same uid
static const uint tfx_drag_variation_hash_axis = 0x9e3779b9u;
//tfxSPAWN_LOCATION_SLOT_MASK
static const uint tfx_spawn_location_slot_mask = (1u << 20) - 1;

tfx_gpu_graph_data tfx_graph(tfx_gpu_particle_push push, uint graph_offset, uint graph) {
	return tfx_load_graph(push, graph_offset + graph);
}

//--- Instance_packing

//The pack helpers truncate like _mm_cvttps_epi32, and mask the two's complement bits as the CPU does
uint tfx_pack16bit_2sscaled(float x, float y, float max_value) {
	return (uint(int(x * max_value)) & 0xFFFFu) | ((uint(int(y * max_value)) & 0xFFFFu) << 16);
}

//The hue byte of tfx_instance::alignment: turns wrapped to +-0.5 as snorm8 in bits 24-31, as tfx__wide_pack_hue8
uint tfx_pack_hue8(float hue_turns) {
	const float wrapped_turns = hue_turns - floor(hue_turns + 0.5);
	return (uint(int(floor(wrapped_turns * 254.0 + 0.5))) & 0xFFu) << 24;
}

//The effect hue in turns from the low 16 bits of the dispatch's property_index, see tfx__pack_hue16
float tfx_dispatch_effect_hue(uint property_index) {
	return float(int(property_index << 16) >> 16) * (1.0 / 65534.0);
}

uint tfx_pack8bit_xyz(float3 v) {
	return (uint(int(v.x * 127.0)) & 0xFFu) | ((uint(int(v.y * 127.0)) & 0xFFu) << 8) | ((uint(int(v.z * 127.0)) & 0xFFu) << 16);
}

uint tfx_pack8bitunorm_xyz(float3 v) {
	return (uint(int(v.x * 255.0)) & 0xFFu) | ((uint(int(v.y * 255.0)) & 0xFFu) << 8) | ((uint(int(v.z * 255.0)) & 0xFFu) << 16);
}

uint2 tfx_pack16bit_quaternion(float4 q) {
	const uint x = uint(int(q.x * 32767.0)) & 0xFFFFu;
	const uint y = uint(int(q.y * 32767.0)) & 0xFFFFu;
	const uint z = uint(int(q.z * 32767.0)) & 0xFFFFu;
	const uint w = uint(int(q.w * 32767.0)) & 0xFFFFu;
	return uint2(x | (y << 16), z | (w << 16));
}

//The euler order of tfx__block_particle_spin, xyzw
float4 tfx_euler_to_quaternion(float pitch, float yaw, float roll) {
	const float sin_pitch = sin(pitch * 0.5), cos_pitch = cos(pitch * 0.5);
	const float sin_yaw = sin(yaw * 0.5), cos_yaw = cos(yaw * 0.5);
	const float sin_roll = sin(roll * 0.5), cos_roll = cos(roll * 0.5);
	const float cos_pitch_cos_yaw = cos_pitch * cos_yaw;
	const float sin_pitch_sin_yaw = sin_pitch * sin_yaw;
	const float sin_pitch_cos_yaw = sin_pitch * cos_yaw;
	const float cos_pitch_sin_yaw = cos_pitch * sin_yaw;
	return float4(
		cos_roll * sin_pitch_cos_yaw + sin_roll * cos_pitch_sin_yaw,
		cos_roll * cos_pitch_sin_yaw - sin_roll * sin_pitch_cos_yaw,
		sin_roll * cos_pitch_cos_yaw - cos_roll * sin_pitch_sin_yaw,
		cos_roll * cos_pitch_cos_yaw + sin_roll * sin_pitch_sin_yaw);
}

//--- Emitter_forces

//tfx__wide_sample_force_profile: one segment, no easing or oscillator, and the far edge is killed rather than clamped
float tfx_sample_force_profile(tfx_gpu_particle_force force, float profile_time) {
	const bool inside = profile_time < 1.0;
	const float time = min(profile_time, 1.0);
	float sample;
	if ((force.type_flags & tfx_force_profile_bezier) != 0) {
		const float inverse = 1.0 - time;
		const float weight1 = (inverse * inverse) * inverse;
		const float weight2 = ((3.0 * inverse) * inverse) * time;
		const float weight3 = ((3.0 * inverse) * time) * time;
		const float weight4 = (time * time) * time;
		sample = ((weight1 * force.profile.x + weight2 * force.profile.y) + weight3 * force.profile.z) + weight4 * force.profile.w;
	} else {
		sample = force.profile.x + (force.profile.w - force.profile.x) * time;
	}
	return inside ? sample : 0.0;
}

//The distance the profiles are sampled at. Floored rather than branched on, so a particle on the origin reads 0 rather than a NaN
float tfx_force_inverse_length(float length_squared) {
	return rsqrt(max(length_squared, tfx_noise_epsilon));
}

void tfx_apply_vortex_radial(tfx_gpu_particle_force force, tfx_gpu_particle_vortex_fluctuation fluctuation, float3 radial, float radial_length_squared, inout float3 medium) {
	const float3 axis = force.axis;
	const float inverse_radial_length = tfx_force_inverse_length(radial_length_squared);
	radial *= inverse_radial_length;
	const float radial_distance = radial_length_squared * inverse_radial_length;

	float scale = force.strength * tfx_sample_force_profile(force, radial_distance * force.falloff_scale);
	if ((force.type_flags & tfx_force_fluctuating) != 0) {
		const float arm_real = dot(radial, fluctuation.reference);
		const float arm_imaginary = dot(radial, fluctuation.reference_turn);
		//The arm raised to the lobe count by squaring, the first factor taken as it is
		float power_real = arm_real;
		float power_imaginary = arm_imaginary;
		bool have_power = false;
		float base_real = arm_real;
		float base_imaginary = arm_imaginary;
		for (uint exponent = fluctuation.lobes; exponent != 0; exponent >>= 1) {
			if ((exponent & 1) != 0) {
				if (have_power) {
					const float next_real = power_real * base_real - power_imaginary * base_imaginary;
					power_imaginary = power_real * base_imaginary + power_imaginary * base_real;
					power_real = next_real;
				} else {
					power_real = base_real;
					power_imaginary = base_imaginary;
					have_power = true;
				}
			}
			if (exponent > 1) {
				const float next_real = base_real * base_real - base_imaginary * base_imaginary;
				base_imaginary = (base_real + base_real) * base_imaginary;
				base_real = next_real;
			}
		}
		//Unrolled over the three harmonics so Slang never emits function-scoped float3 allocas for indexed vector components
		float variation = power_real * fluctuation.harmonic_cos.x + 1.0;
		variation = power_imaginary * fluctuation.harmonic_sin.x + variation;
		float next_real = power_real * arm_real - power_imaginary * arm_imaginary;
		power_imaginary = power_real * arm_imaginary + power_imaginary * arm_real;
		power_real = next_real;
		variation = power_real * fluctuation.harmonic_cos.y + variation;
		variation = power_imaginary * fluctuation.harmonic_sin.y + variation;
		next_real = power_real * arm_real - power_imaginary * arm_imaginary;
		power_imaginary = power_real * arm_imaginary + power_imaginary * arm_real;
		power_real = next_real;
		variation = power_real * fluctuation.harmonic_cos.z + variation;
		variation = power_imaginary * fluctuation.harmonic_sin.z + variation;
		scale *= variation;
	}

	const float3 tangential = cross(axis, radial);
	const float3 flow = axis * force.axial_ratio + (radial * force.radial_ratio + tangential);
	medium = flow * scale + medium;
}

//tfx__wide_apply_vortex_force, with tfx__wide_vortex_fluctuation from the row after it when the force fluctuates
void tfx_apply_vortex_force(tfx_gpu_particle_force force, tfx_gpu_particle_vortex_fluctuation fluctuation, float3 position, inout float3 medium) {
	const float3 offset = position - force.origin;
	const float axial_distance = dot(offset, force.axis);
	const float3 radial = offset - axial_distance * force.axis;
	tfx_apply_vortex_radial(force, fluctuation, radial, dot(radial, radial), medium);
}

void tfx_apply_attract_offset(tfx_gpu_particle_force force, float3 offset, float length_squared, inout float3 medium) {
	const float inverse_length = tfx_force_inverse_length(length_squared);
	const float distance = length_squared * inverse_length;
	float scale = force.strength * tfx_sample_force_profile(force, distance * force.falloff_scale);
	scale *= distance;
	medium = (offset * inverse_length) * scale + medium;
}

//tfx__wide_apply_attract_force: the pull grows with distance towards the edge of the field
void tfx_apply_attract_force(tfx_gpu_particle_force force, float3 position, inout float3 medium) {
	const float3 offset = position - force.origin;
	tfx_apply_attract_offset(force, offset, dot(offset, offset), medium);
}

void tfx_apply_shockwave_offset(tfx_gpu_particle_force force, float front, float3 offset, float length_squared, inout float3 medium) {
	const float inverse_length = tfx_force_inverse_length(length_squared);
	const float distance = length_squared * inverse_length;
	const float profile_time = (front - distance) * force.falloff_scale;
	const float scale = profile_time >= 0.0 ? force.strength * tfx_sample_force_profile(force, profile_time) : 0.0;
	medium = (offset * inverse_length) * scale + medium;
}

//tfx__wide_apply_shockwave_force: the profile runs back from the leading edge, so only particles it hasn't reached need masking
void tfx_apply_shockwave_force(tfx_gpu_particle_force force, float front, float3 position, inout float3 medium) {
	const float3 offset = position - force.origin;
	tfx_apply_shockwave_offset(force, front, offset, dot(offset, offset), medium);
}

//The noise force from its row. Like the CPU it samples the field at the start of tick position and splits against the previous velocity.
//A bounded field fades by its distance from bounded_position, the location frame position for an at_location row
float3 tfx_noise_medium(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, tfx_gpu_particle_force force, tfx_gpu_particle_tick tick, tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_gpu_particle_noise noise, float life, float3 bounded_position, bool bounded_alive) {
	const uint flags = dispatch.flags;
	const uint algorithm = (flags >> tfx_dispatch_noise_algorithm_shift) & 3u;
	float3 direction;
	float amplitude;
	if (algorithm == tfx_noise_white) {
		direction = tfx_white_noise_direction(cold.uid, hot.age, noise.resolution);
		amplitude = force.strength * tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_motion_randomness), life);
	} else {
		const float noise_resolution = (tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_noise_resolution), life) * noise.resolution) * tick.overall_scale;
		const float3 sample_position = hot.position / noise_resolution + noise.offset * tick.overall_scale;
		if (algorithm == tfx_noise_simplex) {
			direction = tfx_simplex_noise_direction(sample_position, life);
		} else if (algorithm == tfx_noise_curl) {
			direction = tfx_curl_noise_direction(sample_position, life);
		} else {
			direction = tfx_value_noise_direction(sample_position);
		}
		amplitude = force.strength * tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_velocity_turbulance), life);
	}

	if ((force.type_flags & tfx_force_bounded) != 0) {
		const float3 offset = bounded_position - force.origin;
		const float length_squared = dot(offset, offset);
		const float distance = length_squared * tfx_force_inverse_length(length_squared);
		amplitude *= bounded_alive ? tfx_sample_force_profile(force, distance * force.falloff_scale) : 0.0;
	}
	float3 medium = direction * amplitude;

	if ((flags & tfx_dispatch_noise_anisotropic) != 0) {
		medium = tfx_split_medium_velocity(hot.velocity, medium, dispatch.noise_swerve_gain_minus_one, dispatch.noise_speed_gain_minus_swerve_gain);
	}
	return medium;
}

//--- Ring_space

float4 tfx_conjugate(float4 q) {
	return float4(-q.xyz, q.w);
}

//tfx__block_particle_transform's two spaces: local at a spawn location, and world
struct tfx_ring_transform {
	uint flags;
	float3 handle;
	float4 emitter_rotation;
	float4 location_rotation;
	float3 location_position;
	uint location_id;					//tfxINVALID when the particle's location slot is out of the table
	float overall_scale;

	float3 to_world(float3 position) {
		if ((flags & tfx_dispatch_relative_location) != 0) {
			float3 world = tfx_rotate_vector(position + handle, emitter_rotation);
			//After the emitter rotation, so the emitter keeps its own angle and the location turns the whole thing into its frame
			if ((flags & tfx_dispatch_location_rotation) != 0) {
				world = tfx_rotate_vector(world, location_rotation);
			}
			return world * overall_scale + location_position;
		}
		return position;
	}

	float3 to_ring(float3 world) {
		if ((flags & tfx_dispatch_relative_location) != 0) {
			float3 position = (world - location_position) / overall_scale;
			if ((flags & tfx_dispatch_location_rotation) != 0) {
				position = tfx_rotate_vector(position, tfx_conjugate(location_rotation));
			}
			return tfx_rotate_vector(position, tfx_conjugate(emitter_rotation)) - handle;
		}
		return world;
	}

	//For velocities and normals: rotation only, because the scale is uniform and velocities are kept in authored units
	float3 direction_to_world(float3 direction) {
		if ((flags & tfx_dispatch_relative_location) == 0) {
			return direction;
		}
		float3 world = tfx_rotate_vector(direction, emitter_rotation);
		if ((flags & tfx_dispatch_location_rotation) != 0) {
			world = tfx_rotate_vector(world, location_rotation);
		}
		return world;
	}

	float3 direction_to_ring(float3 world) {
		if ((flags & tfx_dispatch_relative_location) == 0) {
			return world;
		}
		float3 direction = world;
		if ((flags & tfx_dispatch_location_rotation) != 0) {
			direction = tfx_rotate_vector(direction, tfx_conjugate(location_rotation));
		}
		return tfx_rotate_vector(direction, tfx_conjugate(emitter_rotation));
	}
};

//Location fields reused between global forces and the last tick's world transform so the location table is read once
struct tfx_cached_location {
	float3 position;
	float4 rotation;
	uint local_id;
	bool loaded;
};

tfx_ring_transform tfx_ring_transform_from_cached(tfx_gpu_particle_dispatch dispatch, tfx_gpu_particle_tick tick, tfx_cached_location location) {
	tfx_ring_transform transform;
	transform.flags = dispatch.flags;
	transform.handle = dispatch.handle;
	transform.emitter_rotation = dispatch.emitter_rotation;
	transform.location_rotation = location.rotation;
	transform.location_position = location.position;
	transform.location_id = location.local_id;
	transform.overall_scale = tick.overall_scale;
	return transform;
}

//Only a relative location ring reads the location table
tfx_ring_transform tfx_particle_ring_transform(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, tfx_gpu_particle_tick tick, tfx_gpu_particle_cold cold) {
	tfx_cached_location cached;
	cached.position = float3(0.0, 0.0, 0.0);
	cached.rotation = float4(0.0, 0.0, 0.0, 1.0);
	cached.local_id = tfx_invalid_index;
	cached.loaded = false;
	if ((dispatch.flags & tfx_dispatch_relative_location) != 0) {
		const uint slot = cold.spawn_location & tfx_spawn_location_slot_mask;
		if (slot < dispatch.location_count) {
			const tfx_gpu_spawn_location location = tfx_load_location(push, dispatch.location_offset + slot);
			cached.position = location.position;
			cached.local_id = location.local_id;
			if ((dispatch.flags & tfx_dispatch_location_rotation) != 0) {
				cached.rotation = tfx_unpack16bit_quaternion(location.packed_rotation);
			}
		}
	}
	return tfx_ring_transform_from_cached(dispatch, tick, cached);
}

//A relative particle whose location has gone is removed here, before the write, so it's drawn with no size and isn't captured, which
//is what the CPU's location_alive mask does in the instance pass ahead of its age pass kill
float3 tfx_particle_world_position(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, tfx_gpu_particle_tick tick, inout tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_cached_location cached_location, out float4 location_rotation) {
	const tfx_ring_transform transform = cached_location.loaded ? tfx_ring_transform_from_cached(dispatch, tick, cached_location) : tfx_particle_ring_transform(push, dispatch, tick, cold);
	if ((dispatch.flags & tfx_dispatch_relative_location) != 0 && transform.location_id != cold.spawn_location) {
		hot.flags |= tfx_particle_remove;
	}
	location_rotation = transform.location_rotation;
	return transform.to_world(hot.position);
}

//What a particle update sees of the particle's ring and tick
struct tfx_particle_context {
	tfx_gpu_particle_push push;
	tfx_gpu_particle_dispatch dispatch;
	tfx_gpu_particle_tick tick;
	tfx_gpu_particle_noise noise;		//Only loaded for a ring with a noise force, zero otherwise
	float life;
	uint ring_position;
	bool last_tick;						//The tick the instance is written on, after after_move

	tfx_ring_transform ring_transform(tfx_gpu_particle_cold cold) {
		return tfx_particle_ring_transform(push, dispatch, tick, cold);
	}
};

//tfx__wide_apply_location_forces' frame: the particle less its live location, turned back by the location's rotation. The rows have the
//anchor taken off their origin already. A relative ring is in that frame already. A particle whose location has gone feels none of these rows
struct tfx_location_frame {
	float3 position;
	float4 rotation;
	float time;							//tfx__wide_location_time: the emitter's age as this location sees it
	bool alive;
};

tfx_location_frame tfx_particle_location_frame(tfx_particle_context context, tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold) {
	tfx_location_frame frame;
	frame.position = hot.position;
	frame.rotation = float4(0.0, 0.0, 0.0, 1.0);
	frame.time = 0.0;
	frame.alive = false;
	const uint slot = cold.spawn_location & tfx_spawn_location_slot_mask;
	if (slot < context.dispatch.location_count) {
		const tfx_gpu_spawn_location location = tfx_load_location(context.push, context.dispatch.location_offset + slot);
		frame.alive = location.local_id == cold.spawn_location;
		const float age = location.paused != 0 ? location.age : location.age - context.tick.location_age_offset;
		const float running_time = max(age - context.dispatch.location_delay, 0.0);
		const float loop_length = context.dispatch.location_loop_length;
		frame.time = loop_length > 0.0 ? running_time - floor(running_time / loop_length) * loop_length : running_time;
		if ((context.dispatch.flags & tfx_dispatch_relative_location) == 0) {
			frame.position = hot.position - location.position;
			if ((context.dispatch.flags & tfx_dispatch_location_forces_rotation) != 0) {
				frame.rotation = tfx_unpack16bit_quaternion(location.packed_rotation);
				frame.position = tfx_rotate_vector(frame.position, tfx_conjugate(frame.rotation));
			}
		}
	}
	return frame;
}

//--- Force_rows

//tfx__wide_apply_location_shockwave_force: an at_location row holds the front at location time 0, its speed in radial_ratio and its radius in axial_ratio
void tfx_apply_location_shockwave_force(tfx_gpu_particle_force force, float location_time, float3 position, inout float3 medium) {
	const float front = location_time * force.radial_ratio + force.front;
	if (front <= force.axial_ratio) {
		tfx_apply_shockwave_force(force, front, position, medium);
	}
}

//tfx__wide_location_fluctuation: an at_location row holds each harmonic's weight, turns per millisecond and turn at location time 0
tfx_gpu_particle_vortex_fluctuation tfx_location_fluctuation(tfx_gpu_particle_vortex_fluctuation row, float location_time) {
	float3 turns = row.harmonic_sin * location_time + float3(row.turn_offset_0, row.turn_offset_1, row.turn_offset_2);
	turns -= floor(turns);
	const float3 angle = turns * tfx_two_pi;
	row.harmonic_sin = row.harmonic_cos * sin(angle);
	row.harmonic_cos = row.harmonic_cos * cos(angle);
	return row;
}

//Shared per-tick stage global force rows in world space, with per-force radius/shell early-outs. No divergent continue, or LLVM demotes row to a VGPR
void tfx_apply_global_force_rows(tfx_particle_context context, uint first_row, uint end_row, float3 position, inout float3 medium) {
	for (uint row = first_row; row < end_row; ++row) {
		const tfx_gpu_particle_force force = tfx_load_force(context.push, row);
		const uint type = force.type_flags & tfx_force_type_mask;
		if (type == tfx_force_wind) {
			//Global wind accumulates onto emitter medium rather than overwriting it
			medium += force.axis;
		} else if (type == tfx_force_vortex) {
			const bool fluctuating = (force.type_flags & tfx_force_fluctuating) != 0;
			const uint fluctuation_row = row + 1;
			if (fluctuating) {
				++row;
			}
			const float3 offset = position - force.origin;
			const float axial_distance = dot(offset, force.axis);
			const float3 radial = offset - axial_distance * force.axis;
			const float radial_length_squared = dot(radial, radial);
			if (radial_length_squared * (force.falloff_scale * force.falloff_scale) < 1.0) {
				tfx_gpu_particle_vortex_fluctuation fluctuation = {};
				if (fluctuating) {
					fluctuation = tfx_load_fluctuation(context.push, fluctuation_row);
				}
				tfx_apply_vortex_radial(force, fluctuation, radial, radial_length_squared, medium);
			}
		} else if (type == tfx_force_attract) {
			const float3 offset = position - force.origin;
			const float length_squared = dot(offset, offset);
			if (length_squared * (force.falloff_scale * force.falloff_scale) < 1.0) {
				tfx_apply_attract_offset(force, offset, length_squared, medium);
			}
		} else if (type == tfx_force_shockwave) {
			const float3 offset = position - force.origin;
			const float length_squared = dot(offset, offset);
			const float inner = max(force.front - 1.0 / force.falloff_scale, 0.0);
			if (length_squared <= force.front * force.front && length_squared >= inner * inner) {
				tfx_apply_shockwave_offset(force, force.front, offset, length_squared, medium);
			}
		}
	}
}

//tfx_apply_forces over the tick's force rows, which the CPU packed in its order: wind, vortices, attracts, shockwaves, the same at
//locations, noise; followed by any shared stage global force rows
float3 tfx_force_medium(tfx_particle_context context, tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, out tfx_cached_location cached_location) {
	cached_location.position = float3(0.0, 0.0, 0.0);
	cached_location.rotation = float4(0.0, 0.0, 0.0, 1.0);
	cached_location.local_id = tfx_invalid_index;
	cached_location.loaded = false;
	const uint first_row = context.tick.force_offset;
	const uint emitter_count = context.tick.force_count & tfx_tick_emitter_force_count_mask;
	const uint end_row = first_row + emitter_count;
	const uint global_count = context.tick.force_count >> tfx_tick_global_force_count_shift;
	float3 medium = float3(0.0, 0.0, 0.0);
	if (emitter_count != 0) {
		const bool location_forces = (context.dispatch.flags & tfx_dispatch_location_forces) != 0;
		tfx_location_frame frame = { hot.position, float4(0.0, 0.0, 0.0, 1.0), 0.0, false };
		if (location_forces) {
			frame = tfx_particle_location_frame(context, hot, cold);
		}
		//Noise is always packed as the last emitter force row; keeping it outside the loop stops LICM hoisting all easing curves
		const tfx_gpu_particle_force last_force = tfx_load_force(context.push, end_row - 1);
		const bool has_noise_row = (last_force.type_flags & tfx_force_type_mask) == tfx_force_noise;
		const uint loop_end_row = has_noise_row ? end_row - 1 : end_row;
		float3 location_medium = float3(0.0, 0.0, 0.0);
		for (uint row = first_row; row < loop_end_row; ++row) {
			const tfx_gpu_particle_force force = tfx_load_force(context.push, row);
			const uint type = force.type_flags & tfx_force_type_mask;
			if (type == tfx_force_wind) {
				if ((force.type_flags & tfx_force_location_delay) == 0) {
					//The CPU seeds the medium with the summed wind rather than adding it
					medium = force.axis;
				} else if (!frame.alive || frame.time >= force.front) {
					medium += force.axis;
				}
				continue;
			}
			const bool at_location = location_forces && (force.type_flags & tfx_force_at_location) != 0;
			const float3 position = at_location ? frame.position : hot.position;
			float3 target = at_location ? location_medium : medium;
			//An at_location attract or vortex holds its delay in front, waited out from the particle's location time
			const bool switched_on = !at_location || frame.time >= force.front;
			if (type == tfx_force_vortex) {
				const bool fluctuating = (force.type_flags & tfx_force_fluctuating) != 0;
				const uint fluctuation_row = row + 1;
				if (fluctuating) {
					++row;
				}
				if (switched_on) {
					tfx_gpu_particle_vortex_fluctuation fluctuation = {};
					if (fluctuating) {
						fluctuation = tfx_load_fluctuation(context.push, fluctuation_row);
						if (at_location) {
							fluctuation = tfx_location_fluctuation(fluctuation, frame.time);
						}
					}
					tfx_apply_vortex_force(force, fluctuation, position, target);
				}
			} else if (type == tfx_force_attract) {
				if (switched_on) {
					tfx_apply_attract_force(force, position, target);
				}
			} else if (type == tfx_force_shockwave) {
				if (at_location) {
					tfx_apply_location_shockwave_force(force, frame.time, position, target);
				} else {
					tfx_apply_shockwave_force(force, force.front, position, target);
				}
			}
			if (at_location) {
				location_medium = target;
			} else {
				medium = target;
			}
		}
		if (loop_end_row != first_row && location_forces && frame.alive) {
			medium += tfx_rotate_vector(location_medium, frame.rotation);
		}
		if (has_noise_row) {
			const bool noise_at_location = location_forces && (last_force.type_flags & tfx_force_at_location) != 0;
			//tfx__wide_location_delay_reached: a gone location's particles keep the noise
			const bool noise_on = (last_force.type_flags & tfx_force_location_delay) == 0 || !frame.alive || frame.time >= last_force.front;
			if (noise_on) {
				medium += tfx_noise_medium(context.push, context.dispatch, last_force, context.tick, hot, cold, context.noise, context.life, noise_at_location ? frame.position : hot.position, !noise_at_location || frame.alive);
			}
		}
	}
	if (global_count != 0) {
		const uint global_first_row = context.tick.flags >> tfx_tick_global_force_offset_shift;
		const uint global_end_row = global_first_row + global_count;
		const bool relative = (context.dispatch.flags & tfx_dispatch_relative_location) != 0;
		tfx_ring_transform transform = {};
		float3 global_position = hot.position;
		bool apply_global = true;
		if (relative) {
			transform = context.ring_transform(cold);
			cached_location.position = transform.location_position;
			cached_location.rotation = transform.location_rotation;
			cached_location.local_id = transform.location_id;
			cached_location.loaded = true;
			apply_global = transform.location_id == cold.spawn_location;
			if (apply_global) {
				global_position = transform.to_world(hot.position);
			}
		}
		if (apply_global) {
			float3 global_medium = relative ? float3(0.0, 0.0, 0.0) : medium;
			tfx_apply_global_force_rows(context, global_first_row, global_end_row, global_position, global_medium);
			medium = relative ? medium + transform.direction_to_ring(global_medium) : global_medium;
		}
	}
	return medium;
}

//--- Host_hooks

//Per particle behaviour a host adds with its own entry point over tfx_simulate, such as custom forces or collision. Both run every
//tick in ring space, and neither runs for a removed particle
interface ITfxParticleUpdate {
	//Added to the acceleration before drag and integration, like the built-in forces, from the state at the start of the tick
	float3 acceleration(tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_particle_context context);
	//After the move and before the instance write. Set tfx_particle_remove to kill the particle
	void after_move(inout tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_particle_context context);
}

struct tfx_no_particle_update : ITfxParticleUpdate {
	float3 acceleration(tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_particle_context context) {
		return float3(0.0, 0.0, 0.0);
	}
	void after_move(inout tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_particle_context context) {
	}
};

//What a spawn hook sees of the particle's ring, tick and spawn location
struct tfx_spawn_context {
	tfx_gpu_particle_push push;
	tfx_gpu_particle_dispatch dispatch;	//key and property_index >> 16 tell a host's User emitters apart, the low 16 bits are the effect hue. property_index is global on a stage with global_library_indexes
	tfx_gpu_particle_tick tick;
	uint location_id;					//slot | generation, the low 32 bits of the tfxSpawnLocationID
	uint user_data;						//tfx_SetSpawnLocationUserData
	uint index_in_run;					//Where the particle is among the location's spawns this tick
	uint run_count;
	bool relative;						//Positions are local to the location rather than world space
};

//Places the particles of User emitters the kernel generates, the GPU side of tfx_SetStageSpawnCallback. Spawns the CPU made arrive as
//rows already placed by the callback, so this never sees them
interface ITfxParticleSpawn {
	//After the library has generated the particle as a Point at the location. tfx_hash_unit(spawn.uid, axis) gives deterministic draws on
	//the host's own axes. A spawn impulse has already launched velocity along velocity_normal, so change the two together
	void after_spawn(inout tfx_generated_spawn spawn, tfx_spawn_context context);
}

struct tfx_no_particle_spawn : ITfxParticleSpawn {
	void after_spawn(inout tfx_generated_spawn spawn, tfx_spawn_context context) {
	}
};

//A live particle's instance in world space before it's packed
struct tfx_particle_draw {
	float3 position;
	float stretch;						//The instance's position.w, the stretch graph
	float4 rotation;					//Quaternion xyzw
	float3 alignment;					//Unit vector the billboard aligns to, zero for none
	float intensity;					//Packed 16 bit, within +-128
	float2 size;						//Overall scale applied, packed 16 bit within +-64
	float gradient_map;					//Where the color ramp is sampled
	float curved_alpha;
	float alpha_sharpness;
	float hue;							//Turns, the emitter's hue graph plus the effect's, wrapped when packed. A write hook can set it
	uint image_frame;					//Must stay below the emitter's frame count
	float opacity;						//0..1 opacity multiplier packed as 1 - opacity in curved_alpha_life.w
	bool skip_capture;					//Suppresses interpolation on this write (defaults from tfx_particle_skip_capture)
};

//Changes how a live particle is drawn after its world transform, on the last tick of the fetch only. hot is in ring space
interface ITfxParticleWrite {
	void before_write(inout tfx_particle_draw draw, tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_particle_context context);
}

struct tfx_no_particle_write : ITfxParticleWrite {
	void before_write(inout tfx_particle_draw draw, tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_particle_context context) {
	}
};

//--- Particle_control

//tfx_apply_lookup_velocity, tfx_apply_lookup_weight, tfx_apply_forces, tfx_apply_velocity and tfx_apply_position
void tfx_control_particle<TUpdate : ITfxParticleUpdate>(tfx_particle_context context, inout tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_gpu_graph_data velocity_graph, tfx_gpu_graph_data weight_graph, bool drag_variation, inout tfx_cached_location cached_location, TUpdate update) {
	const tfx_gpu_particle_push push = context.push;
	const tfx_gpu_particle_dispatch dispatch = context.dispatch;
	const tfx_gpu_particle_tick tick = context.tick;
	const float life = context.life;
	const float velocity = tfx_sample_graph(velocity_graph, life) * cold.base_velocity;
	const float weight = tfx_sample_graph(weight_graph, life) * cold.base_weight;
	float3 acceleration = tfx_unpack10bit(cold.velocity_normal) * velocity;
	//A force before its delay, or with nothing to describe this tick, has no row
	if (tick.force_count != 0) {
		acceleration += tfx_force_medium(context, hot, cold, cached_location);
	}
	acceleration += update.acceleration(hot, cold, context);
	acceleration.y -= weight;

	//A particle that has only existed for part of the frame takes that part of the acceleration and drag. A 0ms tick gives the
	//CPU's _mm_min_ps 1 for NaN, where FMin with a NaN is undefined, so it's handled here
	const float age_fraction = tick.frame_length > 0.0 ? min(hot.age / tick.frame_length, 1.0) : 1.0;
	float drag_alpha = tick.drag_alpha;
	float acceleration_scale = tick.acceleration_scale;
	if (drag_variation) {
		const float draw = tfx_white_unit(cold.uid, tfx_drag_variation_hash_axis) * 0.5 + 0.5;
		drag_alpha += tick.drag_alpha_variation * draw;
		acceleration_scale += tick.acceleration_scale_variation * draw;
	}
	drag_alpha *= age_fraction;
	acceleration_scale *= age_fraction;
	hot.velocity = (1.0 - drag_alpha) * hot.velocity + acceleration_scale * acceleration;

	hot.position += hot.velocity * tick.update_time * tick.velocity_adjuster * age_fraction * tick.overall_scale;
}

//Loads cold.spawn_location into cached_location once for non-relative wrap-to-area, returning whether the location is live
bool tfx_resolve_wrap_center(tfx_particle_context context, tfx_gpu_particle_force wrap_row, tfx_gpu_particle_cold cold, inout tfx_cached_location cached_location, out float3 center) {
	if ((wrap_row.type_flags & tfx_force_at_location) == 0u) {
		center = wrap_row.axis;
		return true;
	}
	if (!cached_location.loaded) {
		const uint slot = cold.spawn_location & tfx_spawn_location_slot_mask;
		if (slot < context.dispatch.location_count) {
			const tfx_gpu_spawn_location location = tfx_load_location(context.push, context.dispatch.location_offset + slot);
			cached_location.position = location.position;
			cached_location.local_id = location.local_id;
		}
		cached_location.loaded = true;
	}
	if (cached_location.local_id != cold.spawn_location) {
		center = float3(0.0, 0.0, 0.0);
		return false;
	}
	center = cached_location.position + wrap_row.axis;
	return true;
}

//tfx__control_particle_wrap: wraps non-relative Area particles toroidally around the world-axis-aligned emitter box
void tfx_wrap_particle_to_area(tfx_particle_context context, tfx_gpu_particle_force wrap_row, inout tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, inout tfx_cached_location cached_location) {
	float3 center;
	if (!tfx_resolve_wrap_center(context, wrap_row, cold, cached_location, center)) {
		return;
	}
	const uint active_axes = wrap_row.type_flags & 0x7u;
	const float3 half_size = wrap_row.origin;
	const float3 inv_size = wrap_row.profile.xyz;
	const float3 box_size = half_size * 2.0;
	const float3 rel = hot.position - center;
	float3 shift = float3(0.0, 0.0, 0.0);
	if ((active_axes & 1u) != 0u) {
		shift.x = floor((rel.x + half_size.x) * inv_size.x);
	}
	if ((active_axes & 2u) != 0u) {
		shift.y = floor((rel.y + half_size.y) * inv_size.y);
	}
	if ((active_axes & 4u) != 0u) {
		shift.z = floor((rel.z + half_size.z) * inv_size.z);
	}
	if (shift.x != 0.0 || shift.y != 0.0 || shift.z != 0.0) {
		hot.position -= shift * box_size;
		hot.flags |= tfx_particle_skip_capture;
	}
}

//tfx__block_particle_wrap_fade: cubic smoothstep edge fade in [0, 1] matching the CPU instance pass
float tfx_wrap_particle_fade(tfx_gpu_particle_force wrap_row, float3 position, tfx_gpu_particle_cold cold, tfx_cached_location cached_location) {
	const float inv_wrap_fade = wrap_row.strength;
	if (inv_wrap_fade <= 0.0) {
		return 1.0;
	}
	float3 center;
	if ((wrap_row.type_flags & tfx_force_at_location) == 0u) {
		center = wrap_row.axis;
	} else {
		if (cached_location.local_id != cold.spawn_location) {
			return 1.0;
		}
		center = cached_location.position + wrap_row.axis;
	}
	const uint active_axes = wrap_row.type_flags & 0x7u;
	const float3 abs_rel = abs(position - center);
	float max_norm = 0.0;
	if ((active_axes & 1u) != 0u) {
		max_norm = max(max_norm, abs_rel.x * wrap_row.falloff_scale);
	}
	if ((active_axes & 2u) != 0u) {
		max_norm = max(max_norm, abs_rel.y * wrap_row.front);
	}
	if ((active_axes & 4u) != 0u) {
		max_norm = max(max_norm, abs_rel.z * wrap_row.radial_ratio);
	}
	const float t = saturate((1.0 - max_norm) * inv_wrap_fade);
	return t * t * (3.0 - 2.0 * t);
}

//tfx__control_particle_age for a particle that isn't single
void tfx_age_particle(inout tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, tfx_gpu_particle_tick tick) {
	hot.age += tick.frame_length;
	if (hot.age * cold.inv_max_age >= 1.0) {
		hot.flags |= tfx_particle_remove;
	}
}

//--- Instance_write

//Unit quaternion matching tfx_alignment_frame(alignment), with fallback to identity for a zero vector
float4 tfx_alignment_frame_quaternion(float3 alignment) {
	const float normal_len_sq = dot(alignment, alignment);
	const float3 normal = normal_len_sq > 1e-20 ? alignment * (1.0 / sqrt(normal_len_sq)) : float3(0.0, 0.0, 1.0);
	const float3 raw_tangent = cross(tfx_billboard_up, normal);
	const float tangent_len_sq = dot(raw_tangent, raw_tangent);
	const float3 tangent = tangent_len_sq > 1e-20 ? raw_tangent * (1.0 / sqrt(tangent_len_sq)) : float3(-1.0, 0.0, 0.0);
	//normal and tangent are already unit length and orthogonal, so their cross product is unit length
	const float3 bitangent = cross(normal, tangent);

	//Columns are (tangent, bitangent, normal): branchless-equivalent 4-way selection keeps the trace term >= 1.0
	float4 q;
	float t;
	if (normal.z < 0.0) {
		if (tangent.x > bitangent.y) {
			t = 1.0 + tangent.x - bitangent.y - normal.z;
			q = float4(t, bitangent.x + tangent.y, tangent.z + normal.x, bitangent.z - normal.y);
		} else {
			t = 1.0 - tangent.x + bitangent.y - normal.z;
			q = float4(bitangent.x + tangent.y, t, normal.y + bitangent.z, normal.x - tangent.z);
		}
	} else {
		if (tangent.x < -bitangent.y) {
			t = 1.0 - tangent.x - bitangent.y + normal.z;
			q = float4(tangent.z + normal.x, normal.y + bitangent.z, t, tangent.y - bitangent.x);
		} else {
			t = 1.0 + tangent.x + bitangent.y + normal.z;
			q = float4(bitangent.z - normal.y, normal.x - tangent.z, tangent.y - bitangent.x, t);
		}
	}
	return q * (0.5 / sqrt(max(t, 1e-20)));
}

//tfx__block_particle_spin
//q = conj(a) * q
float4 tfx_conjugate_multiply(float4 a, float4 q) {
	return float4(
		(a.w * q.x - a.x * q.w) + (a.z * q.y - a.y * q.z),
		(a.w * q.y - a.y * q.w) + (a.x * q.z - a.z * q.x),
		(a.w * q.z - a.z * q.w) + (a.y * q.x - a.x * q.y),
		(a.w * q.w + a.x * q.x) + (a.y * q.y + a.z * q.z));
}

//tfx__wide_location_roll_to_packed_quaternion: the roll plus the location's twist about the roll axis, 2 * atan2(x, w), without the atan2
float4 tfx_location_roll_quaternion(float roll, float4 location) {
	const float sin_roll = sin(roll * 0.5);
	const float cos_roll = cos(roll * 0.5);
	const float length_squared = location.x * location.x + location.w * location.w;
	float twist_w = 1.0;
	float twist_x = 0.0;
	if (length_squared > 0.0) {
		const float inverse_length = rsqrt(max(length_squared, 1e-30)) * 0.999;
		twist_w = location.w * inverse_length;
		twist_x = location.x * inverse_length;
	}
	return float4(0.0, 0.0, sin_roll * twist_w + cos_roll * twist_x, cos_roll * twist_w - sin_roll * twist_x);
}

//location_rotation is only read when a relative location ring's locations have rotations
float4 tfx_particle_quaternion(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, tfx_gpu_particle_cold cold, uint pool_slot, float life, float4 location_rotation) {
	const uint flags = dispatch.flags;
	const bool rotate_from_location = (flags & tfx_dispatch_location_rotation) != 0;
	if ((flags & tfx_dispatch_spin_pitch_and_yaw) == 0) {
		float roll = 0.0;
		if ((flags & tfx_dispatch_spin_roll) != 0) {
			roll = tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_roll_spin), life) * tfx_load_cold_roll_spin(push, pool_slot);
		}
		if ((flags & tfx_dispatch_relative_angle) != 0) {
			roll += dispatch.emitter_roll;
		}
		roll += asfloat(cold.rotation_offsets);
		if ((flags & tfx_dispatch_relative_angle) != 0 && rotate_from_location) {
			return tfx_location_roll_quaternion(roll, location_rotation);
		}
		return tfx_euler_to_quaternion(0.0, 0.0, roll);
	}

	const float3 offsets = tfx_unpack10bit(cold.rotation_offsets) * tfx_two_pi;
	float pitch = 0.0;
	float yaw = 0.0;
	float roll = 0.0;
	if ((flags & tfx_dispatch_spin_3d) != 0) {
		const float3 spin = tfx_load_cold_spin_3d(push, pool_slot);
		pitch = tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_pitch_spin), life) * spin.y;
		yaw = tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_yaw_spin), life) * spin.z;
		roll = tfx_sample_graph(tfx_graph(push, dispatch.graph_offset, tfx_graph_roll_spin), life) * spin.x;
	}
	float4 q = tfx_euler_to_quaternion(pitch + offsets.x, yaw + offsets.y, roll + offsets.z);

	if ((flags & tfx_dispatch_prealign_vector) != 0) {
		//Fold the emitter-local alignment frame into the quaternion so rotating the effect or spawn location turns the full 3D basis rigidly
		float4 align_local = float4(0.0, 0.70710678, 0.70710678, 0.0);
		if ((flags & tfx_dispatch_align_emission) != 0) {
			float3 local_alignment = tfx_unpack10bit(cold.velocity_normal);
			if ((flags & tfx_dispatch_align_rotated_emission) == 0) {
				local_alignment = tfx_rotate_vector(local_alignment, float4(-dispatch.emitter_rotation.xyz, dispatch.emitter_rotation.w));
			}
			align_local = tfx_alignment_frame_quaternion(local_alignment);
		}
		q = tfx_multiply_quaternions(align_local, q);
		q = tfx_conjugate_multiply(dispatch.emitter_rotation, q);
		if (rotate_from_location) {
			q = tfx_conjugate_multiply(location_rotation, q);
		}
		q = clamp(q, -1.0, 1.0);
	} else if ((flags & tfx_dispatch_relative_angle) != 0) {
		//conj(emitter) * particle, because the CPU's position transform rotates the opposite way to the vertex shader
		//The location sits in front of the emitter: conj(location * emitter) = conj(emitter) * conj(location)
		if (rotate_from_location) {
			q = tfx_conjugate_multiply(location_rotation, q);
		}
		q = tfx_conjugate_multiply(dispatch.emitter_rotation, q);
	}
	return q;
}

//tfx__block_particle_image_frame without the stored frame: the CPU advances it once per tick before using it, so on the tick a
//particle is aged age it reads image_start_frame + rate * (age + update_time)
uint tfx_particle_image_frame(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, uint pool_slot, tfx_gpu_particle_hot hot, tfx_gpu_particle_tick tick) {
	if (dispatch.end_frame == 0.0 && dispatch.image_frame_rate == 0.0) {
		return 0u;
	}
	float image_frame = tfx_load_cold_image_start_frame(push, pool_slot);
	if (dispatch.image_frame_rate != 0.0) {
		image_frame = image_frame + dispatch.image_frame_rate * 0.001 * hot.age + dispatch.image_frame_rate * tick.update_time;
	}
	const float frames = dispatch.end_frame + 1.0;
	const bool play_once = (dispatch.flags & tfx_dispatch_play_once) != 0;
	const bool reverse_animation = (dispatch.flags & tfx_dispatch_reverse_animation) != 0;
	if (reverse_animation && play_once) {
		image_frame = max(dispatch.end_frame - image_frame, 0.0);
	} else if (play_once) {
		image_frame = min(image_frame, dispatch.end_frame);
	} else {
		//tfxWideMod truncates the quotient
		image_frame = image_frame - float(int(image_frame / frames)) * frames;
		if (reverse_animation) {
			image_frame = dispatch.end_frame - image_frame;
		}
	}
	return uint(int(image_frame));
}

//A removed particle still holding its slot: uncaptured, so the vertex shader zeroes size and stretch, and nothing reads its position, only a valid quaternion and property index
void tfx_write_empty_instance(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, uint ring_position) {
	const uint instance_index = dispatch.instance_start + ring_position;
	tfx_instance instance;
	instance.position = float4(0.0, 0.0, 0.0, 0.0);
	instance.quaternion = uint2(0u, 0x7FFF0000u);
	instance.size = 0;
	instance.alignment = 0;
	instance.intensity_gradient_map = 0;
	instance.curved_alpha_life = 0;
	instance.indexes = dispatch.property_index & 0xFFFF0000u;
	instance.captured_index = instance_index;
	tfx_store_instance(push, instance_index, instance);
}

//tfx__control_particle_instances for one particle, at the context's ring position on the last tick
void tfx_write_particle_instance<TWrite : ITfxParticleWrite>(tfx_particle_context context, tfx_gpu_particle_hot hot, tfx_gpu_particle_cold cold, uint pool_slot, float3 position, float4 location_rotation, float wrap_fade, TWrite write_hook) {
	const tfx_gpu_particle_push push = context.push;
	const tfx_gpu_particle_dispatch dispatch = context.dispatch;
	const tfx_gpu_particle_tick tick = context.tick;
	const float life = context.life;
	const uint ring_position = context.ring_position;
	const uint flags = dispatch.flags;
	const uint graph_offset = dispatch.graph_offset;
	const bool alive = (hot.flags & tfx_particle_remove) == 0;
	if (!alive) {
		tfx_write_empty_instance(push, dispatch, ring_position);
		return;
	}
	tfx_particle_draw draw;
	draw.position = position;

	//----Transform
	const float stretch = dispatch.global_stretch != 0.0 ? tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_stretch), life) * dispatch.global_stretch : 0.0;
	draw.stretch = stretch;
	draw.alignment = float3(0.0, 0.0, 0.0);
	if ((flags & tfx_dispatch_align_emission) != 0) {
		float3 alignment = tfx_unpack10bit(cold.velocity_normal);
		if ((flags & tfx_dispatch_align_rotated_emission) != 0) {
			alignment = tfx_rotate_vector(alignment, dispatch.emitter_rotation);
		}
		if ((flags & tfx_dispatch_location_rotation) != 0) {
			alignment = tfx_rotate_vector(alignment, location_rotation);
		}
		draw.alignment = alignment;
	} else if ((flags & tfx_dispatch_align_emitter) != 0) {
		float3 alignment = tfx_rotate_vector(float3(0.0, 1.0, 0.0), dispatch.emitter_rotation);
		if ((flags & tfx_dispatch_location_rotation) != 0) {
			alignment = tfx_rotate_vector(alignment, location_rotation);
		}
		draw.alignment = alignment;
	}

	//----Spin
	draw.rotation = tfx_particle_quaternion(push, dispatch, cold, pool_slot, life, location_rotation);

	//----Size
	draw.size = float2(0.0, 0.0);
	if ((flags & tfx_dispatch_do_not_render) == 0) {
		const float size_life = min(life, 1.0);
		const float lookup_width = tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_width), size_life);
		float scale_x = cold.base_size_x * lookup_width;
		float scale_y;
		if ((flags & tfx_dispatch_lifetime_uniform_size) != 0) {
			scale_y = lookup_width * cold.base_size_y;
			if ((flags & tfx_dispatch_base_uniform_size) != 0) {
				scale_y = min(scale_x, scale_y);
			}
		} else {
			scale_y = tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_height), size_life) * cold.base_size_y;
		}
		draw.size = float2(scale_x, scale_y) * tick.overall_scale;
	}

	//----Color
	draw.intensity = dispatch.global_intensity * tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_intensity), life) * cold.intensity_factor;
	draw.curved_alpha = tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_curved_alpha), life);
	draw.alpha_sharpness = tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_alpha_sharpness), life);
	if ((flags & tfx_dispatch_random_color) != 0) {
		draw.gradient_map = tfx_load_cold_random_color(push, pool_slot);
	} else {
		draw.gradient_map = tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_gradient_mapper), life);
	}
	draw.hue = (flags & tfx_dispatch_hue) != 0 ? tfx_sample_graph(tfx_graph(push, graph_offset, tfx_graph_hue), life) * (1.0 / 360.0) + tfx_dispatch_effect_hue(dispatch.property_index) : 0.0;
	draw.image_frame = tfx_particle_image_frame(push, dispatch, pool_slot, hot, tick);
	draw.opacity = wrap_fade;
	draw.skip_capture = (hot.flags & tfx_particle_skip_capture) != 0u;

	write_hook.before_write(draw, hot, cold, context);

	const uint inv_opacity = uint(saturate(1.0 - draw.opacity) * 255.0 + 0.5);
	tfx_instance instance;
	instance.position = float4(draw.position, draw.stretch);
	instance.quaternion = tfx_pack16bit_quaternion(draw.rotation);
	instance.size = tfx_pack16bit_2sscaled(draw.size.x, draw.size.y, tfx_size_packed_scale);
	instance.alignment = tfx_pack8bit_xyz(draw.alignment) | tfx_pack_hue8(draw.hue);
	instance.intensity_gradient_map = tfx_pack16bit_2sscaled(draw.intensity, draw.gradient_map, tfx_color_packed_scale);
	instance.curved_alpha_life = tfx_pack8bitunorm_xyz(float3(draw.curved_alpha, draw.alpha_sharpness, life)) | (inv_opacity << 24);

	//----Image frame and interpolation. Only particles that were in the ring at the previous write have somewhere to come from
	const uint instance_index = dispatch.instance_start + ring_position;
	const bool capture = !draw.skip_capture && (flags & tfx_dispatch_capture) != 0 && ring_position + dispatch.spawned_since_write < tick.count;
	//The low 16 bits of property_index are the effect hue
	instance.indexes = (dispatch.property_index & 0xFFFF0000u) | draw.image_frame | (capture ? tfx_capture_bit : 0);
	instance.captured_index = capture ? dispatch.previous_instance_start + ring_position + dispatch.bumped_since_write : instance_index;

	tfx_store_instance(push, instance_index, instance);
}

//--- Spawn_ingest

//A spawn the kernel builds from its tick's block rather than loading a row, see tfx__record_gpu_groups
void tfx_generate_particle<TSpawn : ITfxParticleSpawn>(tfx_gpu_particle_push push, tfx_gpu_particle_dispatch dispatch, tfx_gpu_particle_tick tick, uint spawn_index, TSpawn spawn_hook, out tfx_gpu_particle_hot hot, out tfx_gpu_particle_cold cold, out tfx_gpu_particle_noise noise) {
	const uint block_row = tick.upload_offset;
	const tfx_gpu_spawn_block_a block_a = tfx_load_spawn_block_a(push, block_row);
	const tfx_gpu_spawn_block_b block_b = tfx_load_spawn_block_b(push, block_row + 1);
	const tfx_gpu_spawn_block_c block_c = tfx_load_spawn_block_c(push, block_row + 2);
	tfx_gpu_spawn_block_d block_d = {};
	if ((block_a.flags & tfx_spawn_shape) != 0) {
		block_d = tfx_load_spawn_block_d(push, block_row + 3);
	}
	tfx_gpu_spawn_block_e block_e = {};
	if ((block_a.flags & (tfx_spawn_grid | tfx_spawn_stepped_emission | tfx_spawn_stepped_roll)) != 0) {
		block_e = tfx_load_spawn_block_e(push, block_row + 4);
	}
	//The last run starting at or before the spawn. Neighbouring threads are in the same run, so the search stays coherent
	const uint first_run = block_row + block_a.run_row;
	uint low = 0;
	uint high = block_a.run_count - 1;
	while (low < high) {
		const uint middle = (low + high + 1) >> 1;
		if (tfx_load_spawn_run_first_spawn(push, first_run + middle) <= spawn_index) {
			low = middle;
		} else {
			high = middle - 1;
		}
	}
	const tfx_gpu_spawn_run run = tfx_load_spawn_run(push, first_run + low);
	const bool has_multipliers = run.multipliers_row != 0xFFFFFFFFu;
	tfx_gpu_spawn_multipliers multipliers = {};
	if (has_multipliers) {
		multipliers = tfx_load_spawn_multipliers(push, block_row + run.multipliers_row);
	}
	tfx_generated_spawn spawn = tfx_generate_spawn(block_a, block_b, block_c, block_d, block_e, run, multipliers, has_multipliers, spawn_index);
	if ((block_a.flags & tfx_spawn_user) != 0) {
		tfx_spawn_context context;
		context.push = push;
		context.dispatch = dispatch;
		context.tick = tick;
		context.location_id = run.local_id;
		context.user_data = run.user_data;
		context.index_in_run = spawn_index - run.first_spawn;
		context.run_count = run.count;
		context.relative = (block_a.flags & tfx_spawn_relative) != 0;
		spawn_hook.after_spawn(spawn, context);
	}
	hot.position = spawn.position;
	hot.flags = spawn.user_flags & tfx_particle_user_flags_mask;
	hot.velocity = spawn.velocity;
	hot.age = spawn.age;
	cold.uid = spawn.uid;
	cold.inv_max_age = spawn.inv_max_age;
	cold.velocity_normal = spawn.velocity_normal;
	cold.base_velocity = spawn.base_velocity;
	cold.base_weight = spawn.base_weight;
	cold.base_size_x = spawn.base_size.x;
	cold.base_size_y = spawn.base_size.y;
	cold.intensity_factor = spawn.intensity_factor;
	cold.random_color = spawn.random_color;
	cold.rotation_offsets = spawn.rotation_offsets;
	cold.base_roll_spin = spawn.base_roll_spin;
	cold.base_pitch_spin = spawn.base_pitch_spin;
	cold.base_yaw_spin = spawn.base_yaw_spin;
	//The frame at age 0, as tfx__pack_gpu_group sets it from the bank
	const float image_frame_rate_per_millisecond = dispatch.image_frame_rate * 0.001;
	cold.image_start_frame = spawn.image_frame - image_frame_rate_per_millisecond * spawn.age;
	cold.spawn_location = spawn.spawn_location;
	cold.user_value = spawn.user_value;
	noise.offset = spawn.noise_offset;
	noise.resolution = spawn.noise_resolution;
}

//position % capacity for a position below 2 * capacity, which every ring index sum here is, without an integer divide
uint tfx_wrap_ring(uint position, uint capacity) {
	return position >= capacity ? position - capacity : position;
}

//--- Kernel_body

//The kernel for one ring, push.dispatch_index, with a thread per slot. Dispatch in groups of tfx_group_size
void tfx_simulate<TUpdate : ITfxParticleUpdate, TSpawn : ITfxParticleSpawn, TWrite : ITfxParticleWrite>(uint thread_index, tfx_gpu_particle_push push, TUpdate update, TSpawn spawn_hook, TWrite write_hook) {
	const tfx_gpu_particle_dispatch dispatch = tfx_load_dispatch(push, push.dispatch_index);
	if (thread_index >= dispatch.slot_count) {
		return;
	}
	const uint ring_slot = tfx_wrap_ring(dispatch.slot_start + thread_index, dispatch.capacity);
	const uint pool_slot = dispatch.base + ring_slot;
	const tfx_gpu_graph_data velocity_graph = tfx_graph(push, dispatch.graph_offset, tfx_graph_velocity);
	const tfx_gpu_graph_data weight_graph = tfx_graph(push, dispatch.graph_offset, tfx_graph_weight);
	const bool drag_variation = (dispatch.flags & tfx_dispatch_drag_variation) != 0;
	const bool has_noise = (dispatch.flags & tfx_dispatch_noise) != 0;

	tfx_gpu_particle_hot hot;
	tfx_gpu_particle_cold cold;
	tfx_gpu_particle_noise noise = {};
	bool live = false;
	//Removed before this fetch and waiting for its batch to be bumped: cold is never loaded and hot is never stored
	bool dead = false;
	const uint end_tick = dispatch.first_tick + dispatch.tick_count;
	for (uint tick_index = dispatch.first_tick; tick_index != end_tick; ++tick_index) {
		const tfx_gpu_particle_tick tick = tfx_load_tick(push, tick_index);
		const uint ring_position = tfx_wrap_ring(ring_slot + dispatch.capacity - tick.head, dispatch.capacity);
		if (ring_position >= tick.count) {
			live = false;
			continue;
		}
		//Older particles only ever move towards the head, so the slots past count - spawn_count can only hold this tick's spawns
		const uint first_spawn = tick.count - tick.spawn_count;
		if (ring_position >= first_spawn) {
			if ((tick.flags & tfx_tick_generated) != 0) {
				tfx_generate_particle(push, dispatch, tick, ring_position - first_spawn, spawn_hook, hot, cold, noise);
			} else {
				const uint row = tick.upload_offset + ring_position - first_spawn;
				hot = tfx_load_spawn_hot(push, row);
				cold = tfx_load_spawn_cold(push, row);
				if (has_noise) {
					noise = tfx_load_spawn_noise(push, row);
				}
			}
			//Cold and noise are immutable after spawn, so storing them here avoids carrying them past the tick loop
			tfx_store_cold(push, pool_slot, cold);
			if (has_noise) {
				tfx_store_noise(push, pool_slot, noise);
			}
			dead = false;
		} else if (!live) {
			hot = tfx_load_hot(push, pool_slot);
			dead = (hot.flags & tfx_particle_remove) != 0;
			if (!dead) {
				cold = tfx_load_cold(push, pool_slot);
				if (has_noise) {
					noise = tfx_load_noise(push, pool_slot);
				}
			}
		}
		live = true;

		const bool last_tick = tick_index + 1 == end_tick;
		if (dead) {
			if (last_tick) {
				tfx_write_empty_instance(push, dispatch, ring_position);
			}
			continue;
		}
		tfx_particle_context context;
		context.push = push;
		context.dispatch = dispatch;
		context.tick = tick;
		context.noise = noise;
		context.life = hot.age * cold.inv_max_age;
		context.ring_position = ring_position;
		context.last_tick = last_tick;
		tfx_cached_location cached_location = { float3(0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 1.0), tfx_invalid_index, false };
		const bool has_wrap_box = (tick.flags & tfx_tick_wrap_box) != 0u;
		tfx_gpu_particle_force wrap_row = {};
		//An expired or killed particle holds its slot until its batch expires, and is written with no size
		if ((hot.flags & tfx_particle_remove) == 0) {
			tfx_control_particle(context, hot, cold, velocity_graph, weight_graph, drag_variation, cached_location, update);
			if (has_wrap_box) {
				wrap_row = tfx_load_force(push, tick.force_offset + (tick.force_count & tfx_tick_emitter_force_count_mask));
				tfx_wrap_particle_to_area(context, wrap_row, hot, cold, cached_location);
			}
			update.after_move(hot, cold, context);
		}
		if (last_tick) {
			float4 location_rotation;
			const float3 position = tfx_particle_world_position(push, dispatch, tick, hot, cold, cached_location, location_rotation);
			const float wrap_fade = (has_wrap_box && (hot.flags & tfx_particle_remove) == 0) ? tfx_wrap_particle_fade(wrap_row, position, cold, cached_location) : 1.0;
			tfx_write_particle_instance(context, hot, cold, pool_slot, position, location_rotation, wrap_fade, write_hook);
			hot.flags &= ~tfx_particle_skip_capture;
		}
		tfx_age_particle(hot, cold, tick);
	}

	if (live && !dead) {
		tfx_store_hot(push, pool_slot, hot);
	}
}

//For a host with an update and a spawn hook but no write hook
void tfx_simulate<TUpdate : ITfxParticleUpdate, TSpawn : ITfxParticleSpawn>(uint thread_index, tfx_gpu_particle_push push, TUpdate update, TSpawn spawn_hook) {
	tfx_simulate(thread_index, push, update, spawn_hook, tfx_no_particle_write());
}

//For a host with an update but no spawn or write hook
void tfx_simulate<TUpdate : ITfxParticleUpdate>(uint thread_index, tfx_gpu_particle_push push, TUpdate update) {
	tfx_simulate(thread_index, push, update, tfx_no_particle_spawn(), tfx_no_particle_write());
}

//--- Entry_point

tfx_gpu_particle_push tfx_entry_push_constants() {
	__target_switch {
	TFX_UNIFORM_PUSH_CASES return tfx_uniform_push_constants;
	default: return tfx_push_constants;
	}
}

[shader("compute")]
[numthreads(tfx_group_size, 1, 1)]
void simulate_particles(uint3 thread_id : SV_DispatchThreadID) {
	tfx_simulate<tfx_no_particle_update>(thread_id.x, tfx_entry_push_constants(), tfx_no_particle_update());
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Generation
//----------------------------------------------------------------------------------------------------------------------------------

//tfx_ribbon_compute builds the vertex and index buffers of a bucket's ribbons, one thread per segment. Every ribbon in a bucket has the
//same segment count, which is always a multiple of 32, so a warp never spans two ribbons and the angle type and easing branches stay uniform

//Measured 2.5x faster than 1024 groups
static const uint tfx_ribbon_group_size = 256;

static const uint tfx_angle_type_face_camera = 0;
static const uint tfx_angle_type_fixed_angle = 1;
static const uint tfx_angle_type_minimal_twist = 2;
static const uint tfx_angle_type_half_pipe = 3;

//tfx_ribbon_normal_mode
static const uint tfx_ribbon_normal_radial = 0;
static const uint tfx_ribbon_normal_surface = 1;
//tfxLIGHTING_UNLIT_LAYER, in the lighting word of a ribbon emitter whose layer isn't lit
static const uint tfx_lighting_unlit_layer = 1u << 7;

struct tfx_lag_transform {
	float3 position;
	float4 quaternion;
};

//An emitter's lag ring header from tfx__update_ribbon_lag_ring: slot newest is since_commit ms old and each older slot interval ms more
struct tfx_lag_ring {
	uint header_row;
	float since_commit;
	float interval;
	float frame_length;
	uint newest;
	uint count;
	uint mask;
};

tfx_lag_ring tfx_load_lag_ring(uint segments_index, uint header_row) {
	const uint4 header = tfx_load_ribbon_segment_row(segments_index, header_row);
	tfx_lag_ring ring;
	ring.header_row = header_row;
	ring.since_commit = asfloat(header.x);
	ring.interval = asfloat(header.y);
	ring.frame_length = asfloat(header.z);
	ring.newest = header.w & 0xFFu;
	ring.count = (header.w >> 8) & 0x1FFu;
	ring.mask = (1u << (header.w >> 17)) - 1u;
	return ring;
}

float3 tfx_lag_ring_position(uint segments_index, tfx_lag_ring ring, uint slot) {
	return tfx_load_ribbon_segment(segments_index, ring.header_row + 1 + slot);
}

//The quaternions follow the positions, two to a row
float4 tfx_lag_ring_quaternion(uint segments_index, tfx_lag_ring ring, uint slot) {
	return tfx_unpack16bit_quaternion(tfx_load_ribbon_segment_half(segments_index, ring.header_row + ring.mask + 2 + (slot >> 1), slot & 1u));
}

//The emitter's transform depth along the ribbon back in time. The head is the emitter's transform this update, then the ring's commits
tfx_lag_transform tfx_emitter_transform_at(uint segments_index, tfx_lag_ring ring, float3 head_position, float4 head_quaternion, float frame_lerp, float lag_time, float depth) {
	const float distance_back = (1.0 - frame_lerp) * ring.frame_length + depth * lag_time;
	const float steps_back = (distance_back - ring.since_commit) / ring.interval;
	float3 newer_position = head_position;
	float4 newer_quaternion = head_quaternion;
	uint older_slot = ring.newest;
	float fraction = distance_back / max(ring.since_commit, 1e-6);
	if (steps_back >= 0.0) {
		//Held at the oldest commit while the ring is still filling
		const float clamped_steps = min(steps_back, float(ring.count - 1));
		const uint step = uint(clamped_steps);
		const uint newer_slot = (ring.newest - step) & ring.mask;
		newer_position = tfx_lag_ring_position(segments_index, ring, newer_slot);
		newer_quaternion = tfx_lag_ring_quaternion(segments_index, ring, newer_slot);
		older_slot = step + 1 < ring.count ? (newer_slot - 1) & ring.mask : newer_slot;
		fraction = clamped_steps - float(step);
	}
	float4 older_quaternion = tfx_lag_ring_quaternion(segments_index, ring, older_slot);
	older_quaternion *= dot(newer_quaternion, older_quaternion) < 0.0 ? -1.0 : 1.0;

	tfx_lag_transform result;
	result.position = lerp(newer_position, tfx_lag_ring_position(segments_index, ring, older_slot), fraction);
	result.quaternion = normalize(lerp(newer_quaternion, older_quaternion, fraction));
	return result;
}

float3 tfx_ribbon_world_position(float3 segment_position, float scale, float4 ribbon_quaternion, float3 ribbon_position, float4 emitter_quaternion, float3 emitter_position) {
	return tfx_rotate_vector(tfx_rotate_vector(segment_position * scale, ribbon_quaternion) + ribbon_position, emitter_quaternion) + emitter_position;
}

uint tfx_pack_segment_data(uint ribbon_lerp, uint tessellation, uint tessellation_index, uint side) {
	return (tessellation << 29) | (tessellation_index << 26) | (side << 25) | (ribbon_lerp << 12);
}

//face_normal turned towards right by angle, packed for tfx_ribbon_lit_vertex
uint tfx_bent_ribbon_normal(float3 face_normal, float3 right, float angle) {
	float bend_sin;
	float bend_cos;
	sincos(angle, bend_sin, bend_cos);
	return tfx_pack_octahedral_normal(tfx_safe_normalize(face_normal * bend_cos + right * bend_sin));
}

float3 tfx_sample_ribbon_path_frame(uint segments_index, uint base_index, uint first_sample, float fraction) {
	return lerp(tfx_unpack_octahedral_normal(tfx_load_ribbon_segment_frame(segments_index, base_index + first_sample)),
	            tfx_unpack_octahedral_normal(tfx_load_ribbon_segment_frame(segments_index, base_index + first_sample + 1)), fraction);
}

//The path's rotation minimising frame normal where tfx_sample_ribbon_shape samples, morphed the same way. Not unit length
float3 tfx_sample_ribbon_frame(uint segments_index, int segment, uint segment_count, uint base_index, uint morph_base_index, uint sample_count,
                               float clip_offset, float clip_size, float morph_amount, tfx_gpu_graph_data morph_bias_graph) {
	uint first_sample;
	const float fraction = tfx_ribbon_path_sample_fraction(segment, segment_count, sample_count, clip_offset, clip_size, first_sample);
	const float3 frame = tfx_sample_ribbon_path_frame(segments_index, base_index, first_sample, fraction);
	if (morph_base_index == tfx_invalid_index) {
		return frame;
	}
	const float morph = clamp(morph_amount + tfx_sample_graph(morph_bias_graph, clamp(float(segment) / float(segment_count - 1), 0.0, 1.0)), 0.0, 1.0);
	return lerp(frame, tfx_sample_ribbon_path_frame(segments_index, morph_base_index, first_sample, fraction), morph);
}

void tfx_build_ribbon_segment(tfx_ribbon_bucket_globals push, uint global_index) {
	//The library counts no indexes for an untessellated ribbon, so there's nothing to build
	if (global_index >= push.segment_count * push.ribbon_count || push.tessellation == 0) return;

	const uint local_ribbon_index = global_index / push.segment_count;
	const uint global_ribbon_index = local_ribbon_index + push.ribbon_offset;
	const uint local_segment_index = global_index % push.segment_count;
	const float ribbon_lerp = float(local_segment_index) / float(push.segment_count - 1);

	const tfx_ribbon ribbon = tfx_load_ribbon(push.ribbons_index, global_ribbon_index);
	const float ribbon_age = float(ribbon.age_width & 0xFFFFu) * (1.0 / 65535.0);
	const float ribbon_width = tfx_half_to_float(ribbon.age_width >> 16);
	float effect_scale = tfx_half_to_float(ribbon.scale & 0xFFFFu);
	const uint ribbon_flags = ribbon.start_index_flags >> tfx_ribbon_flags_shift;
	const bool stretched = (ribbon_flags & tfx_ribbon_stretched) != 0u;
	const uint emitter_index = (ribbon.emitter_index_phase_seed & 0xFFFFu) + push.emitter_offset;
	const tfx_ribbon_emitter_frame emitter = tfx_load_ribbon_emitter_frame(push.emitters_index, emitter_index);
	const uint lookup_offset = emitter.lookup_offset;

	//All of a bucket's ribbon segments are in one array, so the segment offset is where this bucket's start
	const uint base_segment_index = push.segment_offset + (ribbon.start_index_flags & tfx_ribbon_start_index_mask);

	const float clip_offset = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_clip_offset, ribbon_age);
	const float clip_size = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_clip_size, ribbon_age);
	const uint phase_seed = ribbon.emitter_index_phase_seed >> 16;
	const float morph_amount = (ribbon_flags & tfx_ribbon_random_morph) != 0
		? tfx_hash_unit(phase_seed, tfx_ribbon_random_morph_axis)
		: tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_morph_amount, ribbon_age);
	const tfx_gpu_graph_data morph_bias_graph = tfx_load_graph_row(push.graphs_index, lookup_offset + tfx_ribbon_graph_morph_bias);
	//The morph block lives in the same bucket as the static one, so it rebases with the same offset
	const uint morph_base_segment_index = emitter.morph_segment_start_index == tfx_invalid_index ? tfx_invalid_index : push.segment_offset + emitter.morph_segment_start_index;

	const tfx_gpu_graph_data noise_envelope_graph = tfx_load_graph_row(push.graphs_index, lookup_offset + tfx_ribbon_graph_noise_envelope);
	const float noise_amplitude = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_noise_amount, ribbon_age);
	const float noise_scroll = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_noise_scroll, ribbon_age);
	const float3 noise_sample_offset = tfx_ribbon_noise_sample_offset(ribbon_age, phase_seed, emitter.noise_phase_range, emitter.noise_speed, emitter.noise_lock_rate, noise_scroll);

	const bool relative = (ribbon_flags & tfx_ribbon_relative) != 0;
	const float4 ribbon_quaternion = tfx_unpack16bit_quaternion(ribbon.quaternion);
	float4 emitter_quaternion = relative ? tfx_unpack16bit_quaternion(emitter.quaternion) : float4(0, 0, 0, 1.0);
	float3 emitter_position = relative ? lerp(emitter.captured_position, emitter.position, push.lerp) : float3(0.0, 0.0, 0.0);
	const bool has_next = local_segment_index < push.segment_count - 1;
	const int neighbour_segment_index = has_next ? int(local_segment_index) + 1 : int(local_segment_index) - 1;
	float4 neighbour_emitter_quaternion = emitter_quaternion;
	float3 neighbour_emitter_position = emitter_position;
	bool lagging = false;
	if (relative && emitter.lag_time > 0.0) {
		const float lag_amount = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_lag_amount, ribbon_age);
		if (lag_amount > 0.0) {
			const tfx_gpu_graph_data lag_profile_graph = tfx_load_graph_row(push.graphs_index, lookup_offset + tfx_ribbon_graph_lag_profile);
			const float neighbour_lerp = clamp(float(neighbour_segment_index) / float(push.segment_count - 1), 0.0, 1.0);
			const tfx_lag_ring lag_ring = tfx_load_lag_ring(push.ribbon_segments_index, push.segment_offset + emitter.lag_block);
			const tfx_lag_transform centre_transform = tfx_emitter_transform_at(push.ribbon_segments_index, lag_ring, emitter.position, emitter_quaternion, push.lerp, emitter.lag_time, lag_amount * tfx_sample_graph(lag_profile_graph, ribbon_lerp));
			const tfx_lag_transform neighbour_transform = tfx_emitter_transform_at(push.ribbon_segments_index, lag_ring, emitter.position, emitter_quaternion, push.lerp, emitter.lag_time, lag_amount * tfx_sample_graph(lag_profile_graph, neighbour_lerp));
			emitter_quaternion = centre_transform.quaternion;
			emitter_position = centre_transform.position;
			neighbour_emitter_quaternion = neighbour_transform.quaternion;
			neighbour_emitter_position = neighbour_transform.position;
			lagging = true;
		}
	}

	const uint sample_count = emitter.sample_count_noise & 0xFFFFFFu;
	const uint noise_packed = emitter.sample_count_noise >> 24;
	float3 current_segment_position = tfx_sample_ribbon_shape(push.ribbon_segments_index, int(local_segment_index), push.segment_count, base_segment_index, morph_base_segment_index, sample_count,
		clip_offset, clip_size, morph_amount, morph_bias_graph, noise_envelope_graph, noise_amplitude, emitter.noise_frequency, noise_sample_offset, noise_packed);
	//Towards the next segment, or from the previous one at the end
	float3 neighbour_segment_position = tfx_sample_ribbon_shape(push.ribbon_segments_index, neighbour_segment_index, push.segment_count, base_segment_index, morph_base_segment_index, sample_count,
		clip_offset, clip_size, morph_amount, morph_bias_graph, noise_envelope_graph, noise_amplitude, emitter.noise_frequency, noise_sample_offset, noise_packed);

	float segment_scale = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_scale, ribbon_age);
	if (stretched) {
		const tfx_ribbon_endpoint_frame endpoint = tfx_load_ribbon_endpoint_frame(push.emitters_index, emitter_index);
		const float axial = relative ? lerp(endpoint.captured_axial_scale, endpoint.axial_scale, push.lerp) : effect_scale;
		effect_scale = endpoint.effect_scale;
		//Endpoints own the axial span from A to B; the ribbon scale graph scales only the perpendicular profile in axial mode
		const float perpendicular = endpoint.endpoint_mode == 2u ? axial : effect_scale * segment_scale;
		const float3 chord = tfx_unpack_octahedral_normal(endpoint.chord_axis);
		const float3 current_local = current_segment_position - endpoint.path_origin;
		current_segment_position = current_local * perpendicular + chord * (dot(current_local, chord) * (axial - perpendicular));
		const float3 neighbour_local = neighbour_segment_position - endpoint.path_origin;
		neighbour_segment_position = neighbour_local * perpendicular + chord * (dot(neighbour_local, chord) * (axial - perpendicular));
		segment_scale = 1.0;
	} else {
		segment_scale *= effect_scale;
	}
	const float3 current_position = tfx_ribbon_world_position(current_segment_position, segment_scale, ribbon_quaternion, ribbon.position, emitter_quaternion, emitter_position);
	const float3 neighbour_position = tfx_ribbon_world_position(neighbour_segment_position, segment_scale, ribbon_quaternion, ribbon.position, neighbour_emitter_quaternion, neighbour_emitter_position);
	const float3 world_forward = tfx_safe_normalize(has_next ? neighbour_position - current_position : current_position - neighbour_position);
	float3 right;

	const uint angle_type = emitter.angle_type & 0xFFu;
	const bool half_pipe = angle_type == tfx_angle_type_half_pipe;
	if (angle_type == tfx_angle_type_face_camera || half_pipe) {
		const float3 to_camera = normalize(push.camera_position.xyz - current_position);
		right = tfx_safe_normalize(cross(world_forward, normalize(to_camera + world_forward)));
	} else if (angle_type == tfx_angle_type_fixed_angle) {
		const float fixed_angle = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_fixed_angle, ribbon_lerp);
		const float c = cos(fixed_angle);
		const float s = sin(fixed_angle);
		if (lagging) {
			const float3 up = tfx_rotate_vector(emitter.fixed_angle_normal, tfx_multiply_quaternions(ribbon_quaternion, emitter_quaternion));
			right = tfx_safe_normalize(cross(world_forward, up));
			right = tfx_safe_normalize(right * c + cross(world_forward, right) * s + world_forward * dot(world_forward, right) * (1.0 - c));
		} else {
			//Built in the ribbon's own space and rotated into the world after
			const float3 forward = tfx_safe_normalize(has_next ? neighbour_segment_position - current_segment_position : current_segment_position - neighbour_segment_position);
			right = tfx_safe_normalize(cross(forward, emitter.fixed_angle_normal));
			right = right * c + cross(forward, right) * s + forward * dot(forward, right) * (1.0 - c);
			right = tfx_safe_normalize(tfx_rotate_vector(right, tfx_multiply_quaternions(ribbon_quaternion, emitter_quaternion)));
		}
	} else {
		//The path's rotation minimising frame, turned with the ribbon like its positions, then made square to the forward that noise and lag bend
		const float3 path_frame = tfx_sample_ribbon_frame(push.ribbon_segments_index, int(local_segment_index), push.segment_count, base_segment_index, morph_base_segment_index,
			sample_count, clip_offset, clip_size, morph_amount, morph_bias_graph);
		const float3 frame = tfx_rotate_vector(tfx_rotate_vector(path_frame, ribbon_quaternion), emitter_quaternion);
		right = tfx_safe_normalize(frame - world_forward * dot(world_forward, frame));
	}

	//The face turned towards the camera, or out from the ribbon's origin, bent towards the edges by the roundness. A half pipe always
	//uses the face, which is also the way it bulges, and is the only one that needs it on a layer that isn't lit
	const uint lighting = emitter.angle_type >> 8;
	const bool lit = (lighting & tfx_lighting_unlit_layer) == 0;
	float3 face_normal = float3(0.0, 0.0, 0.0);
	if (half_pipe || (lit && (lighting & 0xFFu) != tfx_ribbon_normal_radial)) {
		face_normal = tfx_safe_normalize(cross(right, world_forward));
		face_normal *= dot(face_normal, push.camera_position.xyz - current_position) < 0.0 ? -1.0 : 1.0;
	} else if (lit) {
		face_normal = tfx_safe_normalize(current_position - (tfx_rotate_vector(ribbon.position, emitter_quaternion) + emitter_position));
	}
	const float roundness = float((lighting >> 8) & 0xFFu) * (1.0 / 255.0);
	const float quarter_turn = tfx_two_pi * 0.25;

	const uint ribbon_lerp_packed = uint(ribbon_lerp * 2047);
	const float ribbon_is_active = float(ribbon_flags & tfx_ribbon_active);
	//The ribbon's effect scale, which is what the positions above are already scaled by
	const float width = ribbon_width * tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_width_overlength, ribbon_lerp) * effect_scale
		* tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_width, ribbon_age) * ribbon_is_active;

	tfx_ribbon_vertex_row vertex;
	vertex.uv_offset_scale = float2(tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_uv_offset_y, ribbon_age),
	                                tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_uv_scale_y, ribbon_age));
	vertex.ribbon_index = global_ribbon_index;
	vertex.normal = 0u;

	//A half pipe bulges towards the camera by up to half its width, whichever way a negative width graph flips it
	const float bulge = half_pipe ? abs(width) * 0.5 * roundness : 0.0;
	//A negative width swaps the edges, so the normals bend the other way to stay facing out of them
	const float3 bend_right = width < 0.0 ? -right : right;

	const uint vertices_per_segment = (push.tessellation + 1) * 2;
	const uint vertex_base_index = local_ribbon_index * push.segment_count * vertices_per_segment + local_segment_index * vertices_per_segment + push.vertex_offset;
	//One side's vertexes from the edge in to the centre line, then the other's from the centre line out
	for (uint tessellation_step = 0; tessellation_step <= push.tessellation; tessellation_step++) {
		const float t = float(tessellation_step) / float(push.tessellation);
		//A quarter turn from the edge to the centre line on the first side. The second side runs the complementary angle, so it swaps sin and cos
		const float angle = lerp(quarter_turn, 0.0, t);
		float2 across = float2(1.0 - t, t);
		float2 depth_offset = float2(0.0, 0.0);
		if (half_pipe) {
			float angle_sin;
			float angle_cos;
			sincos(angle, angle_sin, angle_cos);
			across = float2(angle_sin, angle_cos);
			depth_offset = float2(angle_cos, angle_sin) * bulge;
		}
		vertex.position = current_position + right * (across.x * 0.5 * width) + face_normal * depth_offset.x;
		vertex.segment_index = tfx_pack_segment_data(ribbon_lerp_packed, push.tessellation, tessellation_step, 0);
		if (lit) {
			vertex.normal = tfx_bent_ribbon_normal(face_normal, bend_right, angle * roundness);
		}
		tfx_store_ribbon_vertex(push.vertexes_index, vertex_base_index + tessellation_step, vertex);

		vertex.position = current_position - right * (across.y * 0.5 * width) + face_normal * depth_offset.y;
		vertex.segment_index = tfx_pack_segment_data(ribbon_lerp_packed, push.tessellation, tessellation_step, 1);
		if (lit) {
			vertex.normal = tfx_bent_ribbon_normal(face_normal, bend_right, (angle - quarter_turn) * roundness);
		}
		tfx_store_ribbon_vertex(push.vertexes_index, vertex_base_index + push.tessellation + 1 + tessellation_step, vertex);
	}

	if (has_next) {
		const uint indexes_per_segment = push.tessellation * 12;
		const uint indexes_per_ribbon = push.segment_count * indexes_per_segment - indexes_per_segment;
		const uint index_base = push.index_offset + local_ribbon_index * indexes_per_ribbon + local_segment_index * indexes_per_segment;
		const uint next_base_vertex = vertex_base_index + vertices_per_segment;
		for (uint quad = 0; quad < push.tessellation; quad++) {
			const uint quad_index = index_base + quad * 12;
			const uint4 first_side = uint4(vertex_base_index + quad, vertex_base_index + quad + 1, next_base_vertex + quad, next_base_vertex + quad + 1);
			const uint4 second_side = first_side + push.tessellation + 1;
			tfx_store_ribbon_triangle(push.indexes_index, quad_index, first_side.xyz);
			tfx_store_ribbon_triangle(push.indexes_index, quad_index + 3, first_side.zyw);
			tfx_store_ribbon_triangle(push.indexes_index, quad_index + 6, second_side.xyz);
			tfx_store_ribbon_triangle(push.indexes_index, quad_index + 9, second_side.zyw);
		}
	}
}

[shader("compute")]
[numthreads(tfx_ribbon_group_size, 1, 1)]
void tfx_ribbon_compute(uint3 thread_id : SV_DispatchThreadID) {
	tfx_build_ribbon_segment(tfx_ribbon_push_constants, thread_id.x);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Trail_Generation
//----------------------------------------------------------------------------------------------------------------------------------

//tfx_trail_compute builds standard tfx_ribbon_vertex_row and index buffers from per-trail circular control-point rings packed into
//the same ribbon staging buffers as tfx_ribbon_compute. Placed after tfx_ribbon_compute so line numbers above stay unchanged.

//tfx_trail_gpu_flag_bits in ribbon.start_index_flags >> 24
static const uint tfx_trail_flag_active = 1u << 0;
static const uint tfx_trail_flag_detached = 1u << 1;

//tfx_trail_style_gpu_flag_bits in emitter.sample_count_noise >> 24
static const uint tfx_trail_style_by_length = 1u << 0;
static const uint tfx_trail_style_tile_uv = 1u << 1;
static const uint tfx_trail_style_use_library_uv_graphs = 1u << 2;
static const uint tfx_trail_style_blade = 1u << 3;

//Byte offsets of the trail style fields packed inside a 128-byte tfx_ribbon_emitter row (see tfx__build_gpu_trail_style_row)
static const uint tfx_trail_style_lookup_offset = 8;
static const uint tfx_trail_style_uv_offset_offset = 16;
static const uint tfx_trail_style_uv_scale_offset = 20;
static const uint tfx_trail_style_frame_length_offset = 24;
static const uint tfx_trail_style_min_segment_length_sq_offset = 28;
static const uint tfx_trail_style_min_speed_offset = 32;
static const uint tfx_trail_style_inverse_speed_range_offset = 36;
static const uint tfx_trail_style_min_width_scale_offset = 40;
static const uint tfx_trail_style_min_intensity_speed_offset = 64;
static const uint tfx_trail_style_inverse_intensity_speed_range_offset = 68;
static const uint tfx_trail_style_min_intensity_scale_offset = 72;
static const uint tfx_trail_style_sample_count_noise_offset = 76;
static const uint tfx_trail_style_trail_time_offset = 84;

struct tfx_trail_style_frame {
	uint lookup_offset;
	uint angle_type;
	float uv_offset;
	float uv_scale;
	float frame_length;
	float min_segment_length_squared;
	float min_speed;
	float inverse_speed_range;
	float min_width_scale;
	float min_intensity_speed;
	float inverse_intensity_speed_range;
	float min_intensity_scale;
	uint sample_count_noise;
	float trail_time;
};

#if defined(TFX_FIXED_BINDINGS)
//Load only the used fields by explicit byte offset so WGSL never emits a full 128-byte struct load per member
tfx_trail_style_frame tfx_load_trail_style(uint buffer_index, uint row) {
	const uint base = row * tfx_ribbon_emitter_row_bytes;
	tfx_trail_style_frame frame;
	frame.lookup_offset = tfx_fixed_ribbon_emitters.Load<uint>(base + tfx_trail_style_lookup_offset);
	frame.angle_type = tfx_fixed_ribbon_emitters.Load<uint>(base + tfx_ribbon_angle_type_offset);
	frame.uv_offset = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_uv_offset_offset);
	frame.uv_scale = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_uv_scale_offset);
	frame.frame_length = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_frame_length_offset);
	frame.min_segment_length_squared = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_min_segment_length_sq_offset);
	frame.min_speed = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_min_speed_offset);
	frame.inverse_speed_range = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_inverse_speed_range_offset);
	frame.min_width_scale = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_min_width_scale_offset);
	frame.min_intensity_speed = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_min_intensity_speed_offset);
	frame.inverse_intensity_speed_range = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_inverse_intensity_speed_range_offset);
	frame.min_intensity_scale = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_min_intensity_scale_offset);
	frame.sample_count_noise = tfx_fixed_ribbon_emitters.Load<uint>(base + tfx_trail_style_sample_count_noise_offset);
	frame.trail_time = tfx_fixed_ribbon_emitters.Load<float>(base + tfx_trail_style_trail_time_offset);
	return frame;
}
#else
TFX_BINDLESS_ACCESS tfx_trail_style_frame tfx_load_trail_style(uint buffer_index, uint row) {
	tfx_trail_style_frame frame;
	frame.lookup_offset = TFX_RIBBON_EMITTER_ROW(buffer_index, row).lookup_offset;
	frame.angle_type = TFX_RIBBON_EMITTER_ROW(buffer_index, row).angle_type;
	const float3 uv_and_frame = TFX_RIBBON_EMITTER_ROW(buffer_index, row).position;
	frame.uv_offset = uv_and_frame.x;
	frame.uv_scale = uv_and_frame.y;
	frame.frame_length = uv_and_frame.z;
	frame.min_segment_length_squared = TFX_RIBBON_EMITTER_ROW(buffer_index, row).age;
	const float3 speed_params = TFX_RIBBON_EMITTER_ROW(buffer_index, row).captured_position;
	frame.min_speed = speed_params.x;
	frame.inverse_speed_range = speed_params.y;
	frame.min_width_scale = speed_params.z;
	const float3 intensity_speed_params = TFX_RIBBON_EMITTER_ROW(buffer_index, row).fixed_angle_normal;
	frame.min_intensity_speed = intensity_speed_params.x;
	frame.inverse_intensity_speed_range = intensity_speed_params.y;
	frame.min_intensity_scale = intensity_speed_params.z;
	frame.sample_count_noise = TFX_RIBBON_EMITTER_ROW(buffer_index, row).sample_count_noise;
	frame.trail_time = TFX_RIBBON_EMITTER_ROW(buffer_index, row).lag_time;
	return frame;
}
#endif

struct tfx_trail_raw_point {
	float3 position;
	uint packed_axis;
};

struct tfx_trail_polyline {
	uint segments_index;
	uint base_segment_index;
	uint newest;
	uint ring_mask;
	uint first_committed;
	uint total_points;
	bool has_virtual_head;
	float head_span;
	float interval;
	float3 head_position;
};

//Mirrors tfx__nlerp_directed_axis: interpolates directed hilt-to-tip axes without a hemisphere sign flip
float3 tfx_nlerp_directed_axis(float3 first, float3 second, float factor) {
	const float3 blended = lerp(first, second, factor);
	const float length_squared = dot(blended, blended);
	if (length_squared >= 1e-8) {
		return blended * rsqrt(length_squared);
	}
	const float3 reference = abs(first.y) < 0.9 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
	const float3 orthogonal = cross(first, reference);
	const float orthogonal_length_squared = dot(orthogonal, orthogonal);
	if (orthogonal_length_squared >= 1e-12) {
		return orthogonal * rsqrt(orthogonal_length_squared);
	}
	return float3(0.0, 1.0, 0.0);
}

//Centripetal knot interval sqrt(length(delta)) clamped at 1e-4 without pow(0, 0.25) traps
float tfx_catmull_rom_knot_delta(float3 delta) {
	return sqrt(sqrt(max(dot(delta, delta), 1e-16)));
}

//Scalar-basis Barry-Goldman centripetal Catmull-Rom (alpha = 0.5) on [point1, point1 + d12] with optional exact analytical tangent dC/du.
//Takes precomputed chord differences (d01, d12, d23) so callers reuse them for tangent fallbacks and speed-width without keeping point0..3 live.
float3 tfx_eval_centripetal_catmull_rom(float3 point1, float3 d01, float3 d12, float3 d23, float fraction, bool need_tangent, out float3 out_tangent) {
	const float delta0 = tfx_catmull_rom_knot_delta(d01);
	const float delta1 = tfx_catmull_rom_knot_delta(d12);
	const float delta2 = tfx_catmull_rom_knot_delta(d23);

	const float r0 = delta1 / delta0;
	const float r2 = delta1 / delta2;
	const float dw1 = delta1 / (delta0 + delta1);
	const float dw2 = delta1 / (delta1 + delta2);

	const float one_minus_u = 1.0 - fraction;
	const float w1 = (delta0 + fraction * delta1) / (delta0 + delta1);
	const float w2 = fraction * dw2;

	const float b1_0 = -(1.0 - w1) * (fraction * r0);
	const float b1_2 = w1 * fraction;
	const float b2_1 = (1.0 - w2) * one_minus_u;
	const float b2_3 = -w2 * (one_minus_u * r2);
	const float b2_2 = 1.0 - b2_1 - b2_3;

	const float c0 = one_minus_u * b1_0;
	const float c2 = one_minus_u * b1_2 + fraction * b2_2;
	const float c3 = fraction * b2_3;

	if (need_tangent) {
		const float db1_0 = (dw1 * fraction - (1.0 - w1)) * r0;
		const float db1_2 = dw1 * fraction + w1;
		const float db2_1 = -dw2 * one_minus_u - (1.0 - w2);
		const float db2_3 = (w2 - dw2 * one_minus_u) * r2;
		const float db2_2 = -db2_1 - db2_3;

		const float dc0 = one_minus_u * db1_0 - b1_0;
		const float dc2 = one_minus_u * db1_2 - b1_2 + fraction * db2_2 + b2_2;
		const float dc3 = fraction * db2_3 + b2_3;
		out_tangent = (-dc0) * d01 + (dc2 + dc3) * d12 + dc3 * d23;
	} else {
		out_tangent = float3(0.0, 0.0, 0.0);
	}
	return point1 + (-c0) * d01 + (c2 + c3) * d12 + c3 * d23;
}

tfx_trail_raw_point tfx_load_trail_raw_point(tfx_trail_polyline polyline, uint virtual_index) {
	tfx_trail_raw_point result;
	if (polyline.has_virtual_head && virtual_index == 0u) {
		result.position = polyline.head_position;
		result.packed_axis = 0u;
		return result;
	}
	const uint committed_offset = polyline.has_virtual_head ? (virtual_index - 1u) : virtual_index;
	const uint ring_slot = (polyline.newest - (polyline.first_committed + committed_offset)) & polyline.ring_mask;
	const uint4 row = tfx_load_ribbon_segment_row(polyline.segments_index, polyline.base_segment_index + ring_slot);
	result.position = asfloat(row.xyz);
	result.packed_axis = row.w;
	return result;
}

//Maps an age measured backward from virtual point 0 onto span (span_index, span_index + 1) and local_fraction in [0, 1]
float tfx_resolve_trail_span(tfx_trail_polyline polyline, float local_age, out uint span_index) {
	if (polyline.has_virtual_head && (local_age < polyline.head_span || polyline.total_points <= 2u)) {
		span_index = 0u;
		return saturate(local_age / polyline.head_span);
	}
	const float past_head = polyline.has_virtual_head ? (local_age - polyline.head_span) : local_age;
	const uint committed_start = polyline.has_virtual_head ? 1u : 0u;
	const uint max_step = polyline.total_points - 2u - committed_start;
	const float steps = clamp(past_head / polyline.interval, 0.0, float(max_step + 1u));
	const uint step = min(uint(steps), max_step);
	span_index = committed_start + step;
	return saturate(steps - float(step));
}

float tfx_trail_edge_speed(float3 center_delta, float3 first_axis, float3 second_axis, float half_width, float inverse_delta_seconds, bool is_blade) {
	float distance_squared = dot(center_delta, center_delta);
	if (is_blade) {
		//max(|c - a|^2, |c + a|^2) == |c|^2 + |a|^2 + 2 * |dot(c, a)|
		const float3 axis_delta = (second_axis - first_axis) * half_width;
		distance_squared += dot(axis_delta, axis_delta) + 2.0 * abs(dot(center_delta, axis_delta));
	}
	return sqrt(distance_squared) * inverse_delta_seconds;
}

//tfx_pack_octahedral_normal divides by L1 norm directly, so orthogonal unit face_normal/right need no rsqrt normalize
uint tfx_pack_bent_trail_normal(float3 face_normal, float3 right, float angle) {
	float bend_sin;
	float bend_cos;
	sincos(angle, bend_sin, bend_cos);
	return tfx_pack_octahedral_normal(face_normal * bend_cos + right * bend_sin);
}

//16 KB SoA workgroup staging (256 segments x 64 bytes, within WebGPU's 16 KB workgroup storage minimum) so all 256 threads expand and write vertices in 100% coalesced bursts with 1 barrier and zero LDS bank conflicts
groupshared uint4 tfx_trail_lds_position_width[tfx_ribbon_group_size];
groupshared uint4 tfx_trail_lds_right_meta[tfx_ribbon_group_size];
groupshared uint4 tfx_trail_lds_normal_bulge[tfx_ribbon_group_size];
groupshared uint4 tfx_trail_lds_uv_ribbon_flat[tfx_ribbon_group_size];

void tfx_build_trail_segment(tfx_ribbon_bucket_globals push, uint global_index) {
	const bool valid_dispatch = push.tessellation != 0u && push.segment_count >= 2u && push.ribbon_count != 0u;
	const uint total_segments = push.segment_count * push.ribbon_count;
	const uint vertices_per_segment = (push.tessellation + 1u) * 2u;
	const uint side_stride = push.tessellation + 1u;
	const uint group_base = global_index & ~(tfx_ribbon_group_size - 1u);
	const uint local_lane = global_index & (tfx_ribbon_group_size - 1u);

	if (valid_dispatch && global_index < total_segments) {
		const uint local_ribbon_index = global_index / push.segment_count;
		const uint global_ribbon_index = local_ribbon_index + push.ribbon_offset;
		const uint local_segment_index = global_index - local_ribbon_index * push.segment_count;
		const float inverse_segment_span = 1.0 / float(push.segment_count - 1u);
		const float segment_fraction = float(local_segment_index) * inverse_segment_span;

		const tfx_ribbon ribbon = tfx_load_ribbon(push.ribbons_index, global_ribbon_index);
		const uint style_index = (ribbon.emitter_index_phase_seed & 0xFFFFu) + push.emitter_offset;
		const tfx_trail_style_frame style = tfx_load_trail_style(push.emitters_index, style_index);

		const float trail_time = max(style.trail_time, 1.0);
		const float inverse_trail_time = 1.0 / trail_time;
		const uint trail_points = style.sample_count_noise & 0xFFFFFFu;
		const uint style_flags = style.sample_count_noise >> 24;
		const uint ring_mask = max(trail_points, 1u) - 1u;
		const float interval = trail_time / float(max(int(trail_points) - 2, 1));

		const uint ribbon_age_width = ribbon.age_width;
		const uint ribbon_scale_packed = ribbon.scale;
		const uint newest = ribbon.quaternion.x & 0xFFFFu;
		const uint count = ribbon.quaternion.x >> 16;
		const float since_commit = float(ribbon.quaternion.y & 0xFFFFu) * (1.0 / 65535.0) * interval;
		const float uv_phase = float(ribbon.quaternion.y >> 16) * (2.0 / 65535.0);

		const uint trail_flags = ribbon.start_index_flags >> tfx_ribbon_flags_shift;
		const bool trail_active = (trail_flags & tfx_trail_flag_active) != 0u;
		const bool detached = (trail_flags & tfx_trail_flag_detached) != 0u;
		const uint base_segment_index = push.segment_offset + (ribbon.start_index_flags & tfx_ribbon_start_index_mask);

		const uint angle_type = style.angle_type & 0xFFu;
		const bool half_pipe = angle_type == tfx_angle_type_half_pipe;
		const bool is_blade = (style_flags & tfx_trail_style_blade) != 0u || angle_type == tfx_angle_type_fixed_angle;
		const bool by_length = (style_flags & tfx_trail_style_by_length) != 0u;
		const bool tile_uv = (style_flags & tfx_trail_style_tile_uv) != 0u;
		const bool use_library_uv_graphs = (style_flags & tfx_trail_style_use_library_uv_graphs) != 0u;

		const uint lighting = style.angle_type >> 8;
		const bool lit = (lighting & tfx_lighting_unlit_layer) == 0u;
		const uint roundness_byte = (lighting >> 8) & 0xFFu;

		//Slot (newest + 1) holds the current live head (or final head on detach). Load unconditionally so every lane in a wave stays coherent.
		const uint live_slot = (newest + 1u) & ring_mask;
		const uint4 live_row = tfx_load_ribbon_segment_row(push.ribbon_segments_index, base_segment_index + live_slot);
		const float3 live_position = asfloat(live_row.xyz);

		const float shift = (1.0 - push.lerp) * style.frame_length;
		const bool speed_width_enabled = style.inverse_speed_range > 0.0;
		const bool speed_intensity_enabled = style.inverse_intensity_speed_range > 0.0;
		const bool speed_sampling_enabled = speed_width_enabled || speed_intensity_enabled;
		const bool can_use_frame_speed = !detached && style.frame_length > 1e-4;
		float3 head_position = live_position;
		float3 head_axis = float3(0.0, 1.0, 0.0);
		float frame_speed = 0.0;
		float head_render_age = 0.0;
		float head_span = since_commit;
		float age_start = 0.0;
		float oldest_age = 0.0;
		uint first_committed = 0u;

		if (detached) {
			//since_commit stays frozen in [0, interval) after detach; add released so short trails drain over full trail_time
			const float released = float(ribbon_age_width & 0xFFFFu) * (1.0 / 65535.0) * trail_time;
			head_render_age = released - shift;
			age_start = max(head_render_age, 0.0);
			oldest_age = released + since_commit + float(max(int(count) - 1, 0)) * interval - shift;
			if (is_blade) {
				head_axis = tfx_unpack_octahedral_normal(live_row.w);
			}
		} else {
			const float3 frame_delta = live_position - ribbon.position;
			head_position = ribbon.position + frame_delta * push.lerp;
			if (speed_sampling_enabled && can_use_frame_speed) {
				frame_speed = length(frame_delta) * (1000.0 / style.frame_length);
			}
			oldest_age = since_commit + float(max(int(count) - 1, 0)) * interval - shift;
			if (shift <= since_commit) {
				first_committed = 0u;
				head_span = since_commit - shift;
				if (is_blade && count > 0u) {
					const float3 live_axis = tfx_unpack_octahedral_normal(live_row.w);
					const float3 newest_axis = tfx_unpack_octahedral_normal(tfx_load_ribbon_segment_frame(push.ribbon_segments_index, base_segment_index + (newest & ring_mask)));
					const float axis_fraction = since_commit > 1e-5 ? saturate(1.0 - shift / since_commit) : 1.0;
					head_axis = tfx_nlerp_directed_axis(newest_axis, live_axis, axis_fraction);
				}
			} else {
				//Skip commits written after render time (tick_end - shift) so lerp stays monotonic across tick boundaries
				first_committed = uint((shift - since_commit) / interval) + 1u;
				head_span = since_commit + float(first_committed) * interval - shift;
				if (is_blade && first_committed < count) {
					const uint older_slot = (newest - first_committed) & ring_mask;
					const uint newer_slot = (newest - (first_committed - 1u)) & ring_mask;
					const float3 older_axis = tfx_unpack_octahedral_normal(tfx_load_ribbon_segment_frame(push.ribbon_segments_index, base_segment_index + older_slot));
					const float3 newer_axis = tfx_unpack_octahedral_normal(tfx_load_ribbon_segment_frame(push.ribbon_segments_index, base_segment_index + newer_slot));
					head_axis = tfx_nlerp_directed_axis(older_axis, newer_axis, saturate(head_span / interval));
				}
			}
		}

		const float age_end = min(trail_time, oldest_age);
		const uint committed_count = count > first_committed ? (count - first_committed) : 0u;
		const bool has_virtual_head = head_span > 1e-5;
		const uint total_points = committed_count + (has_virtual_head ? 1u : 0u);
		const bool collapsed = !trail_active || count == 0u || trail_points < 2u || first_committed >= count || age_end <= age_start || total_points < 2u;

		float3 current_position = head_position;
		float3 right = float3(0.0, 0.0, 0.0);
		float3 face_normal = float3(0.0, 0.0, 1.0);
		float2 uv_offset_scale = float2(0.0, 0.0);
		float width = 0.0;
		float ribbon_lerp = 0.0;
		float speed_intensity_scale = 1.0;

		if (!collapsed) {
			tfx_trail_polyline polyline;
			polyline.segments_index = push.ribbon_segments_index;
			polyline.base_segment_index = base_segment_index;
			polyline.newest = newest;
			polyline.ring_mask = ring_mask;
			polyline.first_committed = first_committed;
			polyline.total_points = total_points;
			polyline.has_virtual_head = has_virtual_head;
			polyline.head_span = head_span;
			polyline.interval = interval;
			polyline.head_position = head_position;

			const float segment_age = lerp(age_start, age_end, segment_fraction);
			const float local_age = segment_age - head_render_age;
			//When detached with by_length, sweep ribbon_lerp from age_start / trail_time to 1 so short trails fade instead of freezing
			ribbon_lerp = by_length ? lerp(saturate(age_start * inverse_trail_time), 1.0, segment_fraction) : saturate(segment_age * inverse_trail_time);

			uint first_index;
			const float local_fraction = tfx_resolve_trail_span(polyline, local_age, first_index);
			const uint second_index = first_index + 1u;
			const bool has_previous_point = first_index > 0u;
			const bool has_next_point = (second_index + 1u) < total_points;
			const bool head_is_point1 = has_virtual_head && first_index == 0u;
			const bool head_is_point0 = has_virtual_head && first_index == 1u;

			const tfx_trail_raw_point point1 = tfx_load_trail_raw_point(polyline, first_index);
			const tfx_trail_raw_point point2 = tfx_load_trail_raw_point(polyline, second_index);
			const float3 d12 = point2.position - point1.position;
			float3 d01 = d12;
			uint packed_axis0 = point1.packed_axis;
			if (has_previous_point) {
				const tfx_trail_raw_point point0 = tfx_load_trail_raw_point(polyline, first_index - 1u);
				d01 = point1.position - point0.position;
				packed_axis0 = point0.packed_axis;
			}
			float3 d23 = d12;
			uint packed_axis3 = point2.packed_axis;
			if (has_next_point) {
				const tfx_trail_raw_point point3 = tfx_load_trail_raw_point(polyline, second_index + 1u);
				d23 = point3.position - point2.position;
				packed_axis3 = point3.packed_axis;
			}

			const bool need_tangent = !is_blade || lit || half_pipe;
			float3 raw_tangent;
			if (total_points >= 3u) {
				current_position = tfx_eval_centripetal_catmull_rom(point1.position, d01, d12, d23, local_fraction, need_tangent, raw_tangent);
			} else {
				current_position = point1.position + d12 * local_fraction;
				raw_tangent = d12;
			}

			float3 forward = float3(0.0, 0.0, 1.0);
			bool degenerate_tangent = false;
			if (need_tangent) {
				const float tangent_length_squared = dot(raw_tangent, raw_tangent);
				if (tangent_length_squared > style.min_segment_length_squared) {
					forward = raw_tangent * rsqrt(tangent_length_squared);
				} else {
					const float3 forward_fallback = d12 + d23;
					const float forward_fallback_sq = dot(forward_fallback, forward_fallback);
					if (forward_fallback_sq > style.min_segment_length_squared) {
						forward = forward_fallback * rsqrt(forward_fallback_sq);
					} else {
						const float3 back_fallback = d01 + d12;
						const float back_fallback_sq = dot(back_fallback, back_fallback);
						if (back_fallback_sq > style.min_segment_length_squared) {
							forward = back_fallback * rsqrt(back_fallback_sq);
						} else {
							degenerate_tangent = true;
						}
					}
				}
			}

			//Finish all reads of chord deltas and head_axis right here so their VGPRs die before graph sampling and stores
			float3 point1_axis = float3(0.0, 1.0, 0.0);
			float3 point2_axis = float3(0.0, 1.0, 0.0);
			if (is_blade) {
				//Blade trails use the directed hilt-to-tip axis verbatim with no orthogonalisation against forward
				point1_axis = head_is_point1 ? head_axis : tfx_unpack_octahedral_normal(point1.packed_axis);
				point2_axis = tfx_unpack_octahedral_normal(point2.packed_axis);
				right = tfx_nlerp_directed_axis(point1_axis, point2_axis, local_fraction);
			}

			const float base_width = tfx_half_to_float(ribbon_age_width >> 16);
			float speed_width_scale = 1.0;
			if (speed_sampling_enabled) {
				//Average adjacent segment speeds at knots point1 and point2 so 180-degree reversals never pinch to zero
				const float half_width = base_width * 0.5;
				const float inverse_interval_seconds = 1000.0 / max(interval, 1e-3);
				const float inverse_head_seconds = 1000.0 / max(head_span, 1e-3);
				const bool short_head = has_virtual_head && head_span < 0.25 * interval;
				const float3 point0_axis = (is_blade && has_previous_point)
					? (head_is_point0 ? head_axis : tfx_unpack_octahedral_normal(packed_axis0))
					: point1_axis;
				const float3 point3_axis = (is_blade && has_next_point)
					? tfx_unpack_octahedral_normal(packed_axis3)
					: point2_axis;

				float speed_12;
				if (head_is_point1) {
					if (short_head) {
						if ((is_blade || !can_use_frame_speed) && has_next_point) {
							speed_12 = tfx_trail_edge_speed(d23, point2_axis, point3_axis, half_width, inverse_interval_seconds, is_blade);
						} else if (!is_blade && can_use_frame_speed) {
							speed_12 = frame_speed;
						} else {
							speed_12 = tfx_trail_edge_speed(d12, point1_axis, point2_axis, half_width, inverse_head_seconds, is_blade);
						}
					} else {
						speed_12 = tfx_trail_edge_speed(d12, point1_axis, point2_axis, half_width, inverse_head_seconds, is_blade);
					}
				} else {
					speed_12 = tfx_trail_edge_speed(d12, point1_axis, point2_axis, half_width, inverse_interval_seconds, is_blade);
				}

				float knot1_speed = speed_12;
				if (has_previous_point) {
					float speed_01;
					if (head_is_point0) {
						speed_01 = short_head
							? ((is_blade || !can_use_frame_speed) ? speed_12 : frame_speed)
							: tfx_trail_edge_speed(d01, point0_axis, point1_axis, half_width, inverse_head_seconds, is_blade);
					} else {
						speed_01 = tfx_trail_edge_speed(d01, point0_axis, point1_axis, half_width, inverse_interval_seconds, is_blade);
					}
					knot1_speed = 0.5 * (speed_01 + speed_12);
				}

				float knot2_speed = speed_12;
				if (has_next_point) {
					const float speed_23 = tfx_trail_edge_speed(d23, point2_axis, point3_axis, half_width, inverse_interval_seconds, is_blade);
					knot2_speed = 0.5 * (speed_12 + speed_23);
				}

				const float local_speed = lerp(knot1_speed, knot2_speed, local_fraction);
				if (speed_width_enabled) {
					speed_width_scale = lerp(style.min_width_scale, 1.0, saturate((local_speed - style.min_speed) * style.inverse_speed_range));
				}
				if (speed_intensity_enabled) {
					speed_intensity_scale = lerp(style.min_intensity_scale, 1.0, saturate((local_speed - style.min_intensity_speed) * style.inverse_intensity_speed_range));
				}
			}

			const float3 to_camera_raw = push.camera_position.xyz - current_position;
			if (!is_blade && !degenerate_tangent) {
				const float3 raw_right = cross(forward, to_camera_raw);
				const float right_length_squared = dot(raw_right, raw_right);
				const float to_camera_length_squared = dot(to_camera_raw, to_camera_raw);
				if (right_length_squared > 1e-12 * to_camera_length_squared) {
					right = raw_right * rsqrt(right_length_squared);
				} else {
					const float3 fallback_up = abs(forward.y) < 0.9 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
					right = tfx_safe_normalize(cross(forward, fallback_up));
				}
			}

			if (half_pipe || lit) {
				const float3 raw_normal = cross(right, forward);
				const float normal_length_squared = dot(raw_normal, raw_normal);
				if (normal_length_squared > 1e-12) {
					face_normal = raw_normal * rsqrt(normal_length_squared);
					face_normal *= dot(face_normal, to_camera_raw) < 0.0 ? -1.0 : 1.0;
				} else {
					face_normal = tfx_safe_normalize(to_camera_raw);
				}
			}

			const float release_fraction = float(ribbon_age_width & 0xFFFFu) * (1.0 / 65535.0);
			if (is_blade || !degenerate_tangent) {
				const float overall_scale = tfx_half_to_float(ribbon_scale_packed & 0xFFFFu);
				const float width_overlength = tfx_ribbon_emitter_graph(push.graphs_index, style.lookup_offset, tfx_ribbon_graph_width_overlength, ribbon_lerp);
				const float width_overtime = use_library_uv_graphs
					? tfx_ribbon_emitter_graph(push.graphs_index, style.lookup_offset, tfx_ribbon_graph_width, release_fraction)
					: 1.0;
				width = base_width * speed_width_scale * width_overlength * width_overtime * overall_scale;
			}

			if (tile_uv) {
				//Back-date uv_phase by shift so tiled textures stay locked in world space across sub-frame render interpolation
				const float coord = uv_phase - ((segment_age + shift) * inverse_trail_time) * style.uv_scale + style.uv_offset;
				uv_offset_scale = float2(coord, 0.0);
			} else if (use_library_uv_graphs) {
				const float library_offset = tfx_ribbon_emitter_graph(push.graphs_index, style.lookup_offset, tfx_ribbon_graph_uv_offset_y, release_fraction);
				const float library_scale = tfx_ribbon_emitter_graph(push.graphs_index, style.lookup_offset, tfx_ribbon_graph_uv_scale_y, release_fraction);
				uv_offset_scale = float2(library_offset + style.uv_offset + uv_phase, library_scale * style.uv_scale);
			} else {
				uv_offset_scale = float2(style.uv_offset + uv_phase, style.uv_scale);
			}
		}

		const uint ribbon_lerp_packed = uint(clamp(ribbon_lerp, 0.0, 1.0) * 2047.0);
		const uint speed_attenuation = uint(clamp(1.0 - speed_intensity_scale, 0.0, 1.0) * 2047.0 + 0.5);
		const bool draw_half_pipe = half_pipe && !collapsed;
		const bool draw_lit = lit && !collapsed;
		const bool bent_lit_normals = draw_lit && roundness_byte != 0u;
		const uint flat_normal = (draw_lit && !bent_lit_normals) ? tfx_pack_octahedral_normal(face_normal) : 0u;
		const float half_width = 0.5 * width;
		const uint packed_meta = ribbon_lerp_packed | (roundness_byte << 11) | (draw_half_pipe ? (1u << 19) : 0u) | (bent_lit_normals ? (1u << 20) : 0u) | (speed_attenuation << 21);

		tfx_trail_lds_position_width[local_lane] = uint4(asuint(current_position.x), asuint(current_position.y), asuint(current_position.z), asuint(half_width));
		tfx_trail_lds_right_meta[local_lane] = uint4(asuint(right.x), asuint(right.y), asuint(right.z), packed_meta);
		tfx_trail_lds_uv_ribbon_flat[local_lane] = uint4(asuint(uv_offset_scale.x), asuint(uv_offset_scale.y), global_ribbon_index, flat_normal);
		if (draw_half_pipe || bent_lit_normals) {
			const float bulge = draw_half_pipe ? abs(half_width) * (float(roundness_byte) * (1.0 / 255.0)) : 0.0;
			tfx_trail_lds_normal_bulge[local_lane] = uint4(asuint(face_normal.x), asuint(face_normal.y), asuint(face_normal.z), asuint(bulge));
		}
	}

	GroupMemoryBarrierWithGroupSync();
	if (!valid_dispatch) return;

	//All 256 threads expand vertices in parallel and write in 100% unit-stride coalesced global bursts
	const uint valid_group_threads = total_segments > group_base ? min(tfx_ribbon_group_size, total_segments - group_base) : 0u;
	const uint total_group_verts = valid_group_threads * vertices_per_segment;
	const uint dst_vert_base = group_base * vertices_per_segment + push.vertex_offset;
	const float quarter_turn = tfx_two_pi * 0.25;
	const float inverse_tessellation = 1.0 / float(push.tessellation);
	const uint step_lanes = tfx_ribbon_group_size / vertices_per_segment;
	const uint step_rem = tfx_ribbon_group_size - step_lanes * vertices_per_segment;
	uint lane = local_lane / vertices_per_segment;
	uint slot = local_lane - lane * vertices_per_segment;

	for (uint vert = local_lane; vert < total_group_verts; vert += tfx_ribbon_group_size) {
		const uint4 pos_width = tfx_trail_lds_position_width[lane];
		const uint4 right_meta = tfx_trail_lds_right_meta[lane];
		const uint4 uv_ribbon_flat = tfx_trail_lds_uv_ribbon_flat[lane];

		const float3 v_position = asfloat(pos_width.xyz);
		const float v_half_width = asfloat(pos_width.w);
		const float3 v_right = asfloat(right_meta.xyz);
		const uint v_meta = right_meta.w;
		const uint v_ribbon_lerp_packed = v_meta & 0x7FFu;
		const bool v_draw_half_pipe = (v_meta & (1u << 19)) != 0u;
		const bool v_bent_lit_normals = (v_meta & (1u << 20)) != 0u;

		const bool is_side1 = slot >= side_stride;
		const uint tessellation_step = is_side1 ? (slot - side_stride) : slot;
		const float step_fraction = float(tessellation_step) * inverse_tessellation;
		const float angle = lerp(quarter_turn, 0.0, step_fraction);

		float signed_across = is_side1 ? (-step_fraction) : (1.0 - step_fraction);
		float3 v_face_normal = float3(0.0, 0.0, 1.0);
		float depth_offset = 0.0;
		uint v_normal = uv_ribbon_flat.w;

		if (v_draw_half_pipe || v_bent_lit_normals) {
			const uint4 normal_bulge = tfx_trail_lds_normal_bulge[lane];
			v_face_normal = asfloat(normal_bulge.xyz);
			if (v_draw_half_pipe) {
				float angle_sin;
				float angle_cos;
				sincos(angle, angle_sin, angle_cos);
				signed_across = is_side1 ? (-angle_cos) : angle_sin;
				depth_offset = (is_side1 ? angle_sin : angle_cos) * asfloat(normal_bulge.w);
			}
			if (v_bent_lit_normals) {
				const float v_roundness = float((v_meta >> 11) & 0xFFu) * (1.0 / 255.0);
				const float3 v_bend_right = v_half_width < 0.0 ? -v_right : v_right;
				const float bend_angle = (is_side1 ? (angle - quarter_turn) : angle) * v_roundness;
				v_normal = tfx_pack_bent_trail_normal(v_face_normal, v_bend_right, bend_angle);
			}
		}

		tfx_ribbon_vertex_row out_vertex;
		out_vertex.position = v_position + v_right * (signed_across * v_half_width);
		if (v_draw_half_pipe) {
			out_vertex.position += v_face_normal * depth_offset;
		}
		out_vertex.segment_index = tfx_pack_segment_data(v_ribbon_lerp_packed, push.tessellation, tessellation_step, is_side1 ? 1u : 0u) | (v_meta >> 21);
		out_vertex.uv_offset_scale = asfloat(uv_ribbon_flat.xy);
		out_vertex.ribbon_index = uv_ribbon_flat.z;
		out_vertex.normal = v_normal;
		tfx_store_ribbon_vertex(push.vertexes_index, dst_vert_base + vert, out_vertex);

		lane += step_lanes;
		slot += step_rem;
		if (slot >= vertices_per_segment) {
			slot -= vertices_per_segment;
			lane += 1u;
		}
	}

	//Write index quads in unit-stride 16-byte coalesced uint4 bursts across the 256-thread workgroup with zero in-loop variable divides
	const uint v4_per_seg = push.tessellation * 3u;
	const uint v4_per_ribbon = (push.segment_count - 1u) * v4_per_seg;
	const uint total_v4s = push.ribbon_count * v4_per_ribbon;
	const uint group_v4_base = group_base * v4_per_seg;
	const uint seg_q = tfx_ribbon_group_size / v4_per_seg;
	const uint seg_r = tfx_ribbon_group_size - seg_q * v4_per_seg;
	const uint rib_q = tfx_ribbon_group_size / v4_per_ribbon;
	const uint rib_r = tfx_ribbon_group_size - rib_q * v4_per_ribbon;
	uint v4_index = group_v4_base + local_lane;
	uint seg_linear = v4_index / v4_per_seg;
	uint rem_seg = v4_index - seg_linear * v4_per_seg;
	uint rib = v4_index / v4_per_ribbon;
	uint rem_rib = v4_index - rib * v4_per_ribbon;

	for (uint pass = 0u; pass < v4_per_seg; pass++) {
		if (v4_index >= total_v4s) {
			break;
		}
		const uint quad = rem_seg / 3u;
		const uint part = rem_seg - quad * 3u;
		const uint a = (seg_linear + rib) * vertices_per_segment + push.vertex_offset + quad;
		const uint b = a + vertices_per_segment;
		uint4 indices;
		if (part == 0u) {
			indices = uint4(a, a + 1u, b, b);
		} else if (part == 1u) {
			indices = uint4(a + 1u, b + 1u, a + side_stride, a + side_stride + 1u);
		} else {
			indices = uint4(b + side_stride, b + side_stride, a + side_stride + 1u, b + side_stride + 1u);
		}
		tfx_store_ribbon_index4(push.indexes_index, push.index_offset + v4_index * 4u, indices);

		v4_index += tfx_ribbon_group_size;
		seg_linear += seg_q;
		rem_seg += seg_r;
		if (rem_seg >= v4_per_seg) {
			rem_seg -= v4_per_seg;
			seg_linear += 1u;
		}
		rib += rib_q;
		rem_rib += rib_r;
		if (rem_rib >= v4_per_ribbon) {
			rem_rib -= v4_per_ribbon;
			rib += 1u;
		}
	}
}

[shader("compute")]
[numthreads(tfx_ribbon_group_size, 1, 1)]
void tfx_trail_compute(uint3 thread_id : SV_DispatchThreadID) {
	tfx_build_trail_segment(tfx_ribbon_push_constants, thread_id.x);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Baked_Playback
//----------------------------------------------------------------------------------------------------------------------------------

//tfxGPUParticlePropertyFlags_reverse_animation in the baked emitter properties flags
static const uint tfx_reverse_animation_flag = 1u << 3;
static const uint tfx_bookend_intro_only_flag = 1u << 4;
static const uint tfx_ribbon_bookend_intro_only_flag = 1u << 31;
static const uint tfx_animation_instance_bookends_flag = 64u;
static const uint tfx_bookend_captured_index_mask = 0x0FFFFFFFu;
static const uint tfx_bookend_pass_shift = 28u;
static const uint tfx_ribbon_bookend_pass_shift = 8u;
static const uint tfx_ribbon_bookend_pass_mask = 0xFFu;

bool tfx_bookend_pass_visible(tfx_animation_instance animation, uint wrap_pass, bool intro_only) {
	if ((animation.flags & tfx_animation_instance_bookends_flag) == 0u) return !intro_only;
	const uint min_pass = animation.bookend_passes & 0xFFu;
	const uint max_pass = (animation.bookend_passes >> 8) & 0xFFu;
	return intro_only ? (wrap_pass == max_pass) : (wrap_pass >= min_pass && wrap_pass <= max_pass);
}

[shader("compute")]
[numthreads(tfx_playback_group_size, 1, 1)]
void tfx_sprite_playback(uint3 thread_id : SV_DispatchThreadID) {
	const tfx_sprite_data_push push = tfx_sprite_data_push_constants;
	const uint index = thread_id.x;
	if (index >= push.billboards_total) return;

	const uint instance_index = tfx_playback_instance_index(push.offsets_index, push.animation_instances_total, index);
	const uint sprite_index_offset = instance_index == 0 ? 0 : tfx_load_offset(push.offsets_index, instance_index - 1);
	const tfx_animation_instance animation = tfx_load_animation_instance(push.animation_instances_index, instance_index);
	float lerp_amount = tfx_playback_frame_lerp(animation);

	const uint sprite_data_index = (index - sprite_index_offset) + animation.offset_into_sprite_data;
	const tfx_instance current = tfx_load_instance_row(push.sprite_data_index, sprite_data_index);
	//A sprite in its first frame interpolates with itself; top 4 bits carry bookend wrap_pass when captured_index is valid
	const bool has_captured = current.captured_index != tfx_invalid_index;
	const uint wrap_pass = has_captured ? (current.captured_index >> tfx_bookend_pass_shift) : 0u;
	const uint captured_index = has_captured ? (current.captured_index & tfx_bookend_captured_index_mask) : sprite_data_index;
	const tfx_instance captured = tfx_load_instance_row(push.sprite_data_index, captured_index);

	const uint property_index = (current.indexes & 0xFFFF0000u) >> 16;
	const tfx_emitter_properties properties = tfx_load_emitter_properties(push.emitter_properties_index, property_index);
	const float4 curved_alpha_life = tfx_unpack_unorm8x4(current.curved_alpha_life);
	//lerp_offset is how far into the frame the sprite spawns, held on the spawn record, which is the captured sprite of the frame after.
	//Until then it has no size
	const float lerp_offset = tfx_unpack_unorm8x4(captured.curved_alpha_life).w;
	const bool intro_only = (properties.flags & tfx_bookend_intro_only_flag) != 0u;
	const bool pass_visible = tfx_bookend_pass_visible(animation, wrap_pass, intro_only);
	const float spawn_scale = (lerp_offset >= 1.0 - lerp_amount && has_captured && pass_visible) ? 1.0 : 0.0;
	//The captured state is the sprite at its spawn time, so interpolate from the spawn point rather than the start of the frame
	lerp_amount = saturate((lerp_amount - (1.0 - lerp_offset)) / max(lerp_offset, 1.0 / 255.0));

	const float3 lerped_position = lerp(captured.position.xyz, current.position.xyz, lerp_amount) * animation.scale + animation.position;
	float4 captured_quaternion = tfx_unpack16bit_quaternion(captured.quaternion);
	const float4 current_quaternion = tfx_unpack16bit_quaternion(current.quaternion);
	captured_quaternion = dot(captured_quaternion, current_quaternion) < 0.0 ? -captured_quaternion : captured_quaternion;
	const float4 lerped_quaternion = lerp(captured_quaternion, current_quaternion, lerp_amount);
	const float2 lerped_scale = lerp(tfx_unpack_uscaled16x2(captured.size), tfx_unpack_uscaled16x2(current.size), lerp_amount) * tfx_size_unpack_scale * spawn_scale * animation.scale;
	const float4 captured_alignment_hue = tfx_unpack_snorm8x4(captured.alignment);
	const float4 current_alignment_hue = tfx_unpack_snorm8x4(current.alignment);
	const float3 lerped_alignment = lerp(captured_alignment_hue.xyz, current_alignment_hue.xyz, lerp_amount);
	//The hue in the top byte is snorm8 half-turns, interpolated the shortest way round so a wrap or loop seam doesn't sweep a whole turn
	const float captured_hue = captured_alignment_hue.w * 0.5;
	const float hue_delta = current_alignment_hue.w * 0.5 - captured_hue;
	const float lerped_hue = captured_hue + (hue_delta - round(hue_delta)) * lerp_amount;
	const float lerped_stretch = lerp(captured.position.w, current.position.w, lerp_amount) * spawn_scale * animation.scale;
	const float2 lerped_intensity_gradient_map = lerp(tfx_unpack_uscaled16x2(captured.intensity_gradient_map), tfx_unpack_uscaled16x2(current.intensity_gradient_map), lerp_amount) * tfx_color_unpack_scale;
	const float3 lerped_curved_alpha_life = lerp(tfx_unpack_unorm8x4(captured.curved_alpha_life).xyz, curved_alpha_life.xyz, lerp_amount);

	uint lerped_frame = properties.start_frame_index;
	uint indexes;
	if (push.animated_shapes != 0) {
		//The same for every thread, so it never diverges. Interpolates the shape's frame, allowing for it wrapping round at the end
		const float reverse_direction = float((properties.flags & tfx_reverse_animation_flag) != 0u);
		const float current_frame = float(current.indexes & 0x00001FFFu);
		const float previous_frame = float(captured.indexes & 0x00001FFFu);
		const float frames = properties.animation_frames;
		const float wrap = (1.0 - reverse_direction) * float(current_frame < previous_frame);
		const float reverse_wrap = reverse_direction * float(previous_frame < current_frame);
		const float frame = lerp(previous_frame + frames * reverse_wrap, current_frame + frames * wrap, lerp_amount);
		//GLSL's mod
		lerped_frame += uint(frame - frames * floor(frame / frames));
		indexes = (current.indexes & 0xFFFFE000u) | lerped_frame;
	} else {
		indexes = current.indexes + lerped_frame;
	}

	tfx_instance sprite;
	sprite.position = float4(lerped_position, lerped_stretch);
	sprite.quaternion = uint2(tfx_pack_snorm16x2(lerped_quaternion.xy), tfx_pack_snorm16x2(lerped_quaternion.zw));
	sprite.size = (uint(lerped_scale.y * tfx_size_packed_scale) << 16) + uint(lerped_scale.x * tfx_size_packed_scale);
	sprite.alignment = tfx_pack_snorm8x4(float4(lerped_alignment, 0)) | tfx_pack_hue8(lerped_hue);
	sprite.intensity_gradient_map = (uint(lerped_intensity_gradient_map.y * tfx_color_packed_scale) << 16) + uint(lerped_intensity_gradient_map.x * tfx_color_packed_scale);
	sprite.curved_alpha_life = tfx_pack_unorm8x4(float4(lerped_curved_alpha_life, 0));
	sprite.indexes = indexes;
	sprite.captured_index = index;
	tfx_store_instance_row(push.billboards_index, index, sprite);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Baked_Playback
//----------------------------------------------------------------------------------------------------------------------------------

[shader("compute")]
[numthreads(tfx_playback_group_size, 1, 1)]
void tfx_ribbon_playback(uint3 thread_id : SV_DispatchThreadID) {
	const tfx_ribbon_data_push push = tfx_ribbon_data_push_constants;
	const uint index = thread_id.x;
	if (index >= push.ribbons_total) return;

	const uint instance_index = tfx_playback_instance_index(push.offsets_index, push.animation_instances_total, index);
	const uint ribbon_index_offset = instance_index == 0 ? 0 : tfx_load_offset(push.offsets_index, instance_index - 1);
	const tfx_animation_instance animation = tfx_load_animation_instance(push.animation_instances_index, instance_index);
	float lerp_amount = tfx_playback_frame_lerp(animation);

	const uint ribbon_record_index = (index - ribbon_index_offset) + animation.offset_into_ribbon_data;
	const tfx_ribbon_instance_data current = tfx_load_baked_ribbon(push.ribbon_data_index, ribbon_record_index);
	//A ribbon in its first frame interpolates with itself
	const uint captured_index = current.captured_index == tfx_invalid_index ? ribbon_record_index : current.captured_index;
	const tfx_ribbon_instance_data captured = tfx_load_baked_ribbon(push.ribbon_data_index, captured_index);

	const uint property_index = (current.additional & 0xFFFF0000u) >> 16;
	const tfx_animation_ribbon_properties properties = tfx_load_ribbon_properties(push.ribbon_properties_index, property_index);
	//The spawn record holds the lerp_offset, and it's the captured ribbon of the frame after, the first one that interpolates from it
	const float lerp_offset = float(captured.additional & 0xFFFFu) * (1.0 / 65535.0);
	const uint wrap_pass = (current.flags >> tfx_ribbon_bookend_pass_shift) & tfx_ribbon_bookend_pass_mask;
	const bool intro_only = (properties.flags & tfx_ribbon_bookend_intro_only_flag) != 0u;
	const bool pass_visible = tfx_bookend_pass_visible(animation, wrap_pass, intro_only);
	const float spawn_scale = (lerp_offset >= 1.0 - lerp_amount && captured_index != ribbon_record_index && pass_visible) ? 1.0 : 0.0;
	//The captured state is the ribbon at its spawn time, so interpolate from the spawn point rather than the start of the frame
	lerp_amount = saturate((lerp_amount - (1.0 - lerp_offset)) / max(lerp_offset, 1.0 / 65535.0));

	const float lerped_age = lerp(captured.position.w, current.position.w, lerp_amount);
	//No width until it's spawned
	const float lerped_width = lerp(captured.width, current.width, lerp_amount) * spawn_scale;
	float4 captured_quaternion = tfx_unpack16bit_quaternion(captured.quaternion);
	const float4 current_quaternion = tfx_unpack16bit_quaternion(current.quaternion);
	captured_quaternion = dot(captured_quaternion, current_quaternion) < 0.0 ? -captured_quaternion : captured_quaternion;
	const float4 lerped_quaternion = lerp(captured_quaternion, current_quaternion, lerp_amount);
	const float2 lerped_intensity_gradient_map = lerp(tfx_unpack_uscaled16x2(captured.intensity_gradient_map), tfx_unpack_uscaled16x2(current.intensity_gradient_map), lerp_amount) * tfx_color_unpack_scale;
	//Packed as live ribbons pack it, sscaled, and lerped in whole steps so a ribbon that doesn't change comes out bit for bit
	const float2 lerped_curved_alpha = round(lerp(tfx_unpack_sscaled16x2(captured.curved_alpha), tfx_unpack_sscaled16x2(current.curved_alpha), lerp_amount));

	tfx_ribbon ribbon;
	ribbon.position = lerp(captured.position.xyz, current.position.xyz, lerp_amount) * animation.scale + animation.position;
	ribbon.age_width = uint(saturate(lerped_age) * 65535.0 + 0.5) | (tfx_float_to_half(lerped_width) << 16);
	ribbon.quaternion = uint2(tfx_pack_snorm16x2(lerped_quaternion.xy), tfx_pack_snorm16x2(lerped_quaternion.zw));
	ribbon.start_index_flags = (current.start_index & tfx_ribbon_start_index_mask) | ((current.flags & 0xFFu) << tfx_ribbon_flags_shift);
	//The baked emitter buffer has one row per ribbon property, so the property index is the emitter index. The seed is a per ribbon constant
	ribbon.emitter_index_phase_seed = (property_index & 0xFFFFu) | (current.phase_seed << 16);
	ribbon.texture_indexes = (current.texture_indexes & 0xFFFFE000u) | properties.start_frame_index;
	ribbon.intensity_gradient_map = (uint(lerped_intensity_gradient_map.y * tfx_color_packed_scale) << 16) + uint(lerped_intensity_gradient_map.x * tfx_color_packed_scale);
	ribbon.curved_alpha = (uint(int(lerped_curved_alpha.x)) & 0xFFFFu) | (uint(int(lerped_curved_alpha.y)) << 16);
	//The hue in the high half of flags in turns, interpolated the shortest way round so a loop seam doesn't sweep a whole turn
	const float captured_hue = tfx_half_to_float(captured.flags >> 16);
	const float hue_delta = tfx_half_to_float(current.flags >> 16) - captured_hue;
	const float lerped_hue = captured_hue + (hue_delta - round(hue_delta)) * lerp_amount;
	ribbon.scale = tfx_float_to_half(lerp(captured.scale, current.scale, lerp_amount) * animation.scale) | (tfx_float_to_half(lerped_hue) << 16);
	tfx_store_ribbon(push.ribbon_output_index, index, ribbon);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Baked_Bounding_boxes
//----------------------------------------------------------------------------------------------------------------------------------

//The bounding box of a baked frame, for export and the auto fit camera. Each thread bounds two sprites or ribbons, half a group apart,
//so a dispatch is half as many groups as there are group sized blocks, then the group reduces to one box and the CPU reduces the groups' boxes

static const uint tfx_bounds_group_size = 128;

groupshared float3 tfx_bounds_min[tfx_bounds_group_size];
groupshared float3 tfx_bounds_max[tfx_bounds_group_size];

//A barrier at every step: warps don't run in lockstep on NVIDIA since Volta, and without one a compiler is free to keep the shared values in registers
void tfx_reduce_bounds(uint local_index, uint group_index, float3 min_vertex, float3 max_vertex, uint bounding_boxes_index) {
	tfx_bounds_min[local_index] = min_vertex;
	tfx_bounds_max[local_index] = max_vertex;
	GroupMemoryBarrierWithGroupSync();
	[unroll]
	for (uint stride = tfx_bounds_group_size / 2; stride > 0; stride >>= 1) {
		if (local_index < stride) {
			tfx_bounds_min[local_index] = min(tfx_bounds_min[local_index], tfx_bounds_min[local_index + stride]);
			tfx_bounds_max[local_index] = max(tfx_bounds_max[local_index], tfx_bounds_max[local_index + stride]);
		}
		GroupMemoryBarrierWithGroupSync();
	}
	if (local_index == 0) {
		tfx_bounding_box box;
		box.min_corner = tfx_bounds_min[0];
		box.max_stretch = 0;
		box.max_corner = tfx_bounds_max[0];
		box.padding = 0;
		tfx_store_bounding_box(bounding_boxes_index, group_index, box);
	}
}

//Where the baked billboard draw puts a sprite's corners. A camera facing sprite (alignment 00 or 10) depends on a camera the bounds don't
//have, so it gets a conservative sphere instead
void tfx_add_sprite_bounds(tfx_sprite_data_push push, uint sprite_data_index, inout float3 min_vertex, inout float3 max_vertex) {
	const tfx_instance sprite = tfx_load_instance_row(push.sprite_data_index, sprite_data_index);
	const tfx_emitter_properties properties = tfx_load_emitter_properties(push.emitter_properties_index, (sprite.indexes & 0xFFFF0000u) >> 16);
	const uint align_flags = (properties.flags & tfx_prealigned_vector_flag) != 0u ? 0x1u : (properties.flags & 0x3u);
	const float2 size = tfx_unpack_uscaled16x2(sprite.size) * tfx_size_unpack_scale;
	const float2 handle = properties.image_handle;
	const float stretch = sprite.position.w;
	const float3 alignment = tfx_unpack_snorm8x3(sprite.alignment);

	if ((align_flags & 0x1u) == 0 || align_flags == 0x2u) {
		//From the quad's centre to its furthest corner, then the handle's offset from the centre, then the stretch on every axis
		const float radius = length(tfx_billboard_corner(0, size, handle) - tfx_billboard_corner(3, size, handle)) * 0.5 + length((float2(0.5, 0.5) - handle) * size) + abs(stretch) * 0.5;
		min_vertex = min(min_vertex, sprite.position.xyz - radius);
		max_vertex = max(max_vertex, sprite.position.xyz + radius);
	} else {
		const float3x3 spin = tfx_quaternion_to_matrix(normalize(tfx_unpack16bit_quaternion(sprite.quaternion)));
		const float3x3 rotation = align_flags == 0x3u ? mul(tfx_alignment_frame(alignment), spin) : spin;
		for (uint corner = 0; corner < 4; ++corner) {
			float3 vertex = mul(rotation, tfx_billboard_corner(corner, size, handle));
			vertex += alignment * sign(dot(vertex, alignment)) * 0.5 * abs(stretch) + sprite.position.xyz;
			min_vertex = min(min_vertex, vertex);
			max_vertex = max(max_vertex, vertex);
		}
	}
}

[shader("compute")]
[numthreads(tfx_bounds_group_size, 1, 1)]
void tfx_sprite_bounds(uint3 group_thread_id : SV_GroupThreadID, uint3 group_id : SV_GroupID) {
	const tfx_sprite_data_push push = tfx_sprite_data_push_constants;
	const uint local_index = group_thread_id.x;
	const uint frame_offset = tfx_load_animation_instance(push.animation_instances_index, 0).offset_into_sprite_data;
	const uint last_sprite_in_frame = push.billboards_total > 0 ? push.billboards_total - 1 : 0;
	const uint sprite_in_frame = group_id.x * tfx_bounds_group_size * 2 + local_index;

	//Clamped rather than returning early, which would leave threads short of the barriers
	float3 min_vertex = float3(99999999.0, 99999999.0, 99999999.0);
	float3 max_vertex = float3(-99999999.0, -99999999.0, -99999999.0);
	tfx_add_sprite_bounds(push, frame_offset + min(sprite_in_frame, last_sprite_in_frame), min_vertex, max_vertex);
	tfx_add_sprite_bounds(push, frame_offset + min(sprite_in_frame + tfx_bounds_group_size, last_sprite_in_frame), min_vertex, max_vertex);
	tfx_reduce_bounds(local_index, group_id.x, min_vertex, max_vertex, push.bounding_boxes_index);
}

//Every drawn segment position, built as tfx_ribbon_compute builds it, expanded by the half width. Only the right vector needs the camera
//or the angle mode, so the half width is the one term spread over every axis. The emitter transform is already folded into the record
void tfx_add_ribbon_bounds(tfx_ribbon_bounds_push push, uint ribbon_index, inout float3 min_vertex, inout float3 max_vertex) {
	const tfx_ribbon_instance_data ribbon = tfx_load_baked_ribbon(push.ribbon_data_index, ribbon_index);
	const tfx_animation_ribbon_properties properties = tfx_load_ribbon_properties(push.ribbon_properties_index, (ribbon.additional >> 16) & 0xFFFFu);
	if (properties.segment_count < 2 || properties.sample_count < 2 || ribbon.start_index == tfx_invalid_index) {
		return;
	}
	const uint lookup_offset = properties.graph_lookup_offset;
	const float age = ribbon.position.w;
	const float clip_offset = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_clip_offset, age);
	const float clip_size = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_clip_size, age);
	const float scale = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_scale, age) * ribbon.scale;
	const float morph_amount = (ribbon.flags & tfx_ribbon_random_morph) != 0
		? tfx_hash_unit(ribbon.phase_seed, tfx_ribbon_random_morph_axis)
		: tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_morph_amount, age);
	const float width_overtime = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_width, age);
	const float ribbon_is_active = float(ribbon.flags & tfx_ribbon_active);
	const float4 quaternion = tfx_unpack16bit_quaternion(ribbon.quaternion);
	const tfx_gpu_graph_data morph_bias_graph = tfx_load_graph_row(push.graphs_index, lookup_offset + tfx_ribbon_graph_morph_bias);
	const tfx_gpu_graph_data noise_envelope_graph = tfx_load_graph_row(push.graphs_index, lookup_offset + tfx_ribbon_graph_noise_envelope);
	const float noise_amplitude = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_noise_amount, age);
	const float noise_scroll = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_noise_scroll, age);
	const float3 noise_sample_offset = tfx_ribbon_noise_sample_offset(age, ribbon.phase_seed, properties.noise_phase_range, properties.noise_speed, properties.noise_lock_rate, noise_scroll);

	for (uint segment = 0; segment < properties.segment_count; ++segment) {
		const float3 segment_position = tfx_sample_ribbon_shape(push.ribbon_segments_index, int(segment), properties.segment_count, ribbon.start_index, properties.morph_segment_start_index, properties.sample_count,
			clip_offset, clip_size, morph_amount, morph_bias_graph, noise_envelope_graph, noise_amplitude, properties.noise_frequency, noise_sample_offset, properties.noise_packed);
		const float3 world_position = tfx_rotate_vector(segment_position * scale, quaternion) + ribbon.position.xyz;
		const float width_overlength = tfx_ribbon_emitter_graph(push.graphs_index, lookup_offset, tfx_ribbon_graph_width_overlength, float(segment) / float(properties.segment_count - 1));
		//A width graph is free to go negative, the quad just flips, so the half extent is the magnitude
		const float half_width = abs(ribbon.width * width_overlength * width_overtime) * ribbon_is_active * 0.5;
		min_vertex = min(min_vertex, world_position - half_width);
		max_vertex = max(max_vertex, world_position + half_width);
	}
}

[shader("compute")]
[numthreads(tfx_bounds_group_size, 1, 1)]
void tfx_ribbon_bounds(uint3 group_thread_id : SV_GroupThreadID, uint3 group_id : SV_GroupID) {
	const tfx_ribbon_bounds_push push = tfx_ribbon_bounds_push_constants;
	const uint local_index = group_thread_id.x;
	const uint frame_offset = tfx_load_animation_instance(push.animation_instances_index, 0).offset_into_ribbon_data;
	const uint last_ribbon_in_frame = push.ribbons_total > 0 ? push.ribbons_total - 1 : 0;
	const uint ribbon_in_frame = group_id.x * tfx_bounds_group_size * 2 + local_index;

	float3 min_vertex = float3(99999999.0, 99999999.0, 99999999.0);
	float3 max_vertex = float3(-99999999.0, -99999999.0, -99999999.0);
	tfx_add_ribbon_bounds(push, frame_offset + min(ribbon_in_frame, last_ribbon_in_frame), min_vertex, max_vertex);
	tfx_add_ribbon_bounds(push, frame_offset + min(ribbon_in_frame + tfx_bounds_group_size, last_ribbon_in_frame), min_vertex, max_vertex);
	tfx_reduce_bounds(local_index, group_id.x, min_vertex, max_vertex, push.bounding_boxes_index);
}

//==================================================================================================================================
//        Vertex_Shaders
//==================================================================================================================================

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Vertex
//----------------------------------------------------------------------------------------------------------------------------------

#if defined(TFX_FIXED_BINDINGS)
[shader("vertex")]
tfx_billboard_output tfx_billboard_vertex(uint vertex_id : SV_VertexID, uint instance_id : SV_InstanceID) {
	return tfx_live_billboard(tfx_billboard_entry_push(), tfx_unpack_billboard_input(tfx_load_draw_instance(instance_id)), tfx_quad_indexes[vertex_id]);
}
#else
[shader("vertex")]
tfx_billboard_output tfx_billboard_vertex(tfx_billboard_input input, uint vertex_id : SV_VertexID) {
	return tfx_live_billboard(tfx_billboard_entry_push(), input, tfx_quad_indexes[vertex_id]);
}
#endif

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Lit_Vertex
//----------------------------------------------------------------------------------------------------------------------------------

#if defined(TFX_FIXED_BINDINGS)
[shader("vertex")]
tfx_lit_billboard_output tfx_billboard_lit_vertex(uint vertex_id : SV_VertexID, uint instance_id : SV_InstanceID) {
	const uint corner = tfx_quad_indexes[vertex_id];
	tfx_billboard_placement placement;
	const tfx_billboard_vertex_data output = tfx_live_billboard_data(tfx_billboard_entry_push(), tfx_unpack_billboard_input(tfx_load_draw_instance(instance_id)), corner, placement);
	return tfx_lit_billboard(output, corner, placement);
}
#else
[shader("vertex")]
tfx_lit_billboard_output tfx_billboard_lit_vertex(tfx_billboard_input input, uint vertex_id : SV_VertexID) {
	const uint corner = tfx_quad_indexes[vertex_id];
	tfx_billboard_placement placement;
	const tfx_billboard_vertex_data output = tfx_live_billboard_data(tfx_billboard_entry_push(), input, corner, placement);
	return tfx_lit_billboard(output, corner, placement);
}
#endif

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Baked_Vertex
//----------------------------------------------------------------------------------------------------------------------------------

#if defined(TFX_FIXED_BINDINGS)
[shader("vertex")]
tfx_billboard_output tfx_billboard_baked_vertex(uint vertex_id : SV_VertexID, uint instance_id : SV_InstanceID) {
	return tfx_baked_billboard(tfx_baked_billboard_entry_push(), tfx_unpack_billboard_input(tfx_load_draw_instance(instance_id)), tfx_quad_indexes[vertex_id]);
}
#else
[shader("vertex")]
tfx_billboard_output tfx_billboard_baked_vertex(tfx_billboard_input input, uint vertex_id : SV_VertexID) {
	return tfx_baked_billboard(tfx_baked_billboard_entry_push(), input, tfx_quad_indexes[vertex_id]);
}
#endif

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Baked_Lit_Vertex
//----------------------------------------------------------------------------------------------------------------------------------

#if defined(TFX_FIXED_BINDINGS)
[shader("vertex")]
tfx_lit_billboard_output tfx_billboard_baked_lit_vertex(uint vertex_id : SV_VertexID, uint instance_id : SV_InstanceID) {
	const uint corner = tfx_quad_indexes[vertex_id];
	tfx_billboard_placement placement;
	const tfx_billboard_vertex_data output = tfx_baked_billboard_data(tfx_baked_billboard_entry_push(), tfx_unpack_billboard_input(tfx_load_draw_instance(instance_id)), corner, placement);
	return tfx_lit_billboard(output, corner, placement);
}
#else
[shader("vertex")]
tfx_lit_billboard_output tfx_billboard_baked_lit_vertex(tfx_billboard_input input, uint vertex_id : SV_VertexID) {
	const uint corner = tfx_quad_indexes[vertex_id];
	tfx_billboard_placement placement;
	const tfx_billboard_vertex_data output = tfx_baked_billboard_data(tfx_baked_billboard_entry_push(), input, corner, placement);
	return tfx_lit_billboard(output, corner, placement);
}
#endif

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Vertex
//----------------------------------------------------------------------------------------------------------------------------------

#if defined(TFX_FIXED_BINDINGS)
//The vertexes tfx_ribbon_compute built, read from the buffer it wrote
[shader("vertex")]
tfx_ribbon_output tfx_ribbon_vertex(uint vertex_id : SV_VertexID) {
	const tfx_ribbon_vertex_row vertex = tfx_load_draw_ribbon_vertex(vertex_id);
	tfx_ribbon_input input;
	input.position = vertex.position;
	input.segment_index = vertex.segment_index;
	input.uv_offset_scale = vertex.uv_offset_scale;
	input.ribbon_index = vertex.ribbon_index;
	return tfx_ribbon_draw(tfx_ribbon_push_constants, input);
}
#else
[shader("vertex")]
tfx_ribbon_output tfx_ribbon_vertex(tfx_ribbon_input input) {
	return tfx_ribbon_draw(tfx_ribbon_push_constants, input);
}
#endif

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Lit_Vertex
//----------------------------------------------------------------------------------------------------------------------------------

//tfx_ribbon_input with the normal tfx_ribbon_compute wrote, which the pipeline's vertex format has to include at location 4
struct tfx_lit_ribbon_input {
	[[vk::location(0)]] float3 position : POSITION;
	[[vk::location(1)]] uint segment_index : SEGMENT_INDEX;
	[[vk::location(2)]] float2 uv_offset_scale : UV_OFFSET_SCALE;
	[[vk::location(3)]] uint ribbon_index : RIBBON_INDEX;
	[[vk::location(4)]] uint normal : NORMAL;
};

tfx_lit_ribbon_output tfx_lit_ribbon(tfx_ribbon_bucket_globals push, tfx_ribbon_input input, uint packed_normal) {
	const tfx_ribbon_vertex_data output = tfx_ribbon_draw_data(push, input);
	tfx_lit_ribbon_output lit;
	lit.position = output.position;
	lit.tex_coord = output.tex_coord;
	lit.texture_indexes = output.texture_indexes;
	lit.intensity_curved_alpha_map = output.intensity_curved_alpha_map;
#if !defined(TFX_FIXED_BINDINGS)
	lit.image_index = output.image_index;
#endif
	lit.ribbon_across = output.ribbon_across;
	lit.hue_coefficients = output.hue_coefficients;
	lit.normal = tfx_unpack_octahedral_normal(packed_normal);
	const tfx_ribbon ribbon = tfx_load_ribbon(push.ribbons_index, input.ribbon_index);
	lit.lighting = tfx_load_ribbon_emitter_lighting(push.emitters_index, (ribbon.emitter_index_phase_seed & 0xFFFFu) + push.emitter_offset);
	return lit;
}

#if defined(TFX_FIXED_BINDINGS)
[shader("vertex")]
tfx_lit_ribbon_output tfx_ribbon_lit_vertex(uint vertex_id : SV_VertexID) {
	const tfx_ribbon_vertex_row vertex = tfx_load_draw_ribbon_vertex(vertex_id);
	tfx_ribbon_input input;
	input.position = vertex.position;
	input.segment_index = vertex.segment_index;
	input.uv_offset_scale = vertex.uv_offset_scale;
	input.ribbon_index = vertex.ribbon_index;
	return tfx_lit_ribbon(tfx_ribbon_push_constants, input, vertex.normal);
}
#else
[shader("vertex")]
tfx_lit_ribbon_output tfx_ribbon_lit_vertex(tfx_lit_ribbon_input lit_input) {
	tfx_ribbon_input input;
	input.position = lit_input.position;
	input.segment_index = lit_input.segment_index;
	input.uv_offset_scale = lit_input.uv_offset_scale;
	input.ribbon_index = lit_input.ribbon_index;
	return tfx_lit_ribbon(tfx_ribbon_push_constants, input, lit_input.normal);
}
#endif

//==================================================================================================================================
//        Fragment_Shaders
//==================================================================================================================================

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

[shader("fragment")]
float4 tfx_billboard_fragment(tfx_billboard_output input) : SV_Target {
	return tfx_premultiply(tfx_shade_billboard_parts(input));
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Cutout_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

//Layers that write depth: cut at the emitter's alpha threshold and opaque, so draw with blending off and depth write on, before the rest
[shader("fragment")]
float4 tfx_billboard_cutout_fragment(tfx_billboard_output input) : SV_Target {
	const tfx_particle_shade shade = tfx_shade_billboard_parts(input);
	if (shade.alpha < float((input.indexes.y >> 16) & 0xFFu) * (1.0 / 255.0)) discard;
	return float4(shade.color, 1.0);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Lit_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

[shader("fragment")]
float4 tfx_billboard_lit_fragment(tfx_lit_billboard_output input) : SV_Target {
	tfx_particle_shade shade = tfx_shade_billboard_parts(input);
	shade.color = tfx_light_particle(tfx_lit_billboard_view(), shade.color, tfx_lit_billboard_normal(input), input.lighting);
	return tfx_premultiply(shade);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Billboard_Lit_Cutout_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

[shader("fragment")]
float4 tfx_billboard_lit_cutout_fragment(tfx_lit_billboard_output input) : SV_Target {
	const tfx_particle_shade shade = tfx_shade_billboard_parts(input);
	if (shade.alpha < float((input.indexes.y >> 16) & 0xFFu) * (1.0 / 255.0)) discard;
	return float4(tfx_light_particle(tfx_lit_billboard_view(), shade.color, tfx_lit_billboard_normal(input), input.lighting), 1.0);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

[shader("fragment")]
float4 tfx_ribbon_fragment(tfx_ribbon_output input) : SV_Target {
	return tfx_premultiply(tfx_shade_ribbon_parts(input)) * tfx_thin_ribbon_fade(input.ribbon_across);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Cutout_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

//Ribbons on layers that write depth: the thin-ribbon fade goes into the alpha before the threshold test, so a tapering ribbon ends instead of dashing
[shader("fragment")]
float4 tfx_ribbon_cutout_fragment(tfx_ribbon_output input) : SV_Target {
	const tfx_particle_shade shade = tfx_shade_ribbon_parts(input);
	if (shade.alpha * tfx_thin_ribbon_fade(input.ribbon_across) < float(input.texture_indexes.z) * (1.0 / 255.0)) discard;
	return float4(shade.color, 1.0);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Lit_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

[shader("fragment")]
float4 tfx_ribbon_lit_fragment(tfx_lit_ribbon_output input) : SV_Target {
	tfx_particle_shade shade = tfx_shade_ribbon_parts(input);
	shade.color = tfx_light_particle(tfx_lit_ribbon_view(), shade.color, tfx_safe_normalize(input.normal), input.lighting);
	return tfx_premultiply(shade) * tfx_thin_ribbon_fade(input.ribbon_across);
}

//----------------------------------------------------------------------------------------------------------------------------------
//        Ribbon_Lit_Cutout_Fragment
//----------------------------------------------------------------------------------------------------------------------------------

[shader("fragment")]
float4 tfx_ribbon_lit_cutout_fragment(tfx_lit_ribbon_output input) : SV_Target {
	const tfx_particle_shade shade = tfx_shade_ribbon_parts(input);
	if (shade.alpha * tfx_thin_ribbon_fade(input.ribbon_across) < float(input.texture_indexes.z) * (1.0 / 255.0)) discard;
	return float4(tfx_light_particle(tfx_lit_ribbon_view(), shade.color, tfx_safe_normalize(input.normal), input.lighting), 1.0);
}
