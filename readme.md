# TimelineFX C/C++ Particle Effects Library

TimelineFX is a fast, render-agnostic, **[MIT-licensed open-source](License.txt)** C/C++ particle effects runtime with zero royalties and zero engine lock-in. Design your effects in the [TimelineFX Particle Editor](https://www.rigzsoft.co.uk/timelinefx) and drop the runtime directly into any custom engine or renderer.

Effects are fully 3D. For 2D orthographic XY games you render them flat on `z = 0` (`+Y` up, camera `front = {0, 0, -1}`), spin effects in-plane with `tfx_SetEffectYaw` (about Z, clockwise looking down `-Z`), set `axis = {0, 0, 1}` on `tfxGlobalForce_vortex`, and size `Line` beams via `tfx_GetEmitterLineLength`.

## Usage

The library is 1 cpp file and 2 header files, with no external dependencies:
* `timelinefx.h` - the public API. This is the only header your game needs to include.
* `timelinefx_internal.h` - everything internal to the library (allocator, containers, SIMD, threading, file IO). Included by `timelinefx.cpp`; you don't need to include it yourself.
* `timelinefx.cpp` - the implementation.

Options for including the library in your project:
* Copy the three files into your project and `#include "timelinefx.h"`.
* Add the `TimelineFXLib` folder to your include directories, add `timelinefx.cpp` to your build, and `#include "timelinefx.h"`.
* Build `timelinefx.cpp` into your own static or dynamic library, link it, and `#include "timelinefx.h"`.

The API is C compatible (`extern "C"`), so it can be used directly from C as well as C++ (or bound from other languages).

The library is render agnostic: you provide the renderer and image loader. The [Shaders](Shaders) folder ships the exact Slang shaders the editor uses to draw its preview, compiled from a single file for Vulkan, D3D12, D3D11, OpenGL, WebGPU, SDL3 GPU, and Metal, along with a [readme](Shaders/readme.md) explaining every entry point and binding model.

The basic flow is:
1. `tfx_BeginTimelineFX` to start up the library and its worker threads.
2. `tfx_LoadEffectLibrary` to load a `.tfx` package (or a library saved as a folder), passing callbacks to load shape images into your renderer.
3. `tfx_CreateStage` to create a stage where your effects will be updated.
4. `tfx_CreateEffectTemplate` and `tfx_AddEffectTemplateToStage` to start an effect playing.
5. `tfx_UpdateStage` every frame, then upload the instance buffer (`tfx_GetInstanceBuffer` / `tfx_GetInstanceBufferByLayer`) and ribbon buffers and draw them.
6. `tfx_EndTimelineFX` when you're done.

Every function is documented in `timelinefx.h`, with a table of contents at the top so you can jump straight to any section.

The library prints one-line tips, starting `TimelineFX tip:`, when it sees a likely mistake (for example an effect that spawns at user spawn locations being added without locations, or a GPU emitter whose ring is full). Each prints once, at the moment it happens. If your particles don't appear, check your log for them first. `tfx_SetPrintCallback` routes every message through your own logger, and defining `TFX_DISABLE_TIPS` compiles tips out. Errors start `TimelineFX error:` and are always on (for example running out of memory pools). In debug builds a failed assert prints `TimelineFX assert failed:` through the callback and then hits `assert`; define your own `TFX_ASSERT` when compiling `timelinefx.cpp` to override it. `tfx_Print` prints through the same callback so your own backend logs can go to the same stream.

### Inspection & Diagnostics

* `tfx_PrintStage` / `tfx_DescribeStage` reports a stage's live health as text.
* `tfx_PrintLibrary` / `tfx_DescribeLibrary` lists every effect, trail, bookmark, LOD range, emitter, and shape in a `.tfx` library.
* `tfx_PrintAnimationManager` / `tfx_DescribeAnimationManager` lists every baked animation, duration, frame count, bookend wrap/outro range, peak sprite/ribbon counts, bounds, and shapes in a `.tfxsd` file.
* `tfx_PrintDescriptorProperties` lists the property names `tfx_GetDescriptorProperty` accepts.
* The `tfx_inspect` CLI tool prints the full description of any `.tfx` library or `.tfxsd` sprite-data file from the command line.
* Programmatic getters (`tfx_GetLibraryVersion`, `tfx_GetEmitterLineLength`, `tfx_GetAnimationCount` / `tfx_GetAnimationName`, `tfx_GetEffectApproximateBounds`) expose the same metadata without parsing text.
* If you integrate with a coding agent, point it at the [agents](agents) folder: short notes on [GPU particles](agents/gpu-particles.md), [user spawn locations](agents/user-spawn-locations.md), and [integration checks](agents/integration-checks.md).

## Features

* **Open-source MIT license** ([License.txt](License.txt)) — free to embed in commercial and non-commercial titles with no royalties or runtime licensing restrictions.
* **Simple C-compatible API** with zero external dependencies and pluggable memory allocation callbacks so your engine owns all allocations.
* **Fast CPU simulation** using multithreading and SIMD intrinsics (SSE4.1 minimum, optional AVX/FMA, NEON on ARM64), tested on Windows, Linux, and macOS.
* **Particles & ribbons**: 3D billboards and GPU compute-generated ribbons (trails, beams, lightning, spells) with noise, lag, morphing paths, and clipping.
* **Lightweight ribbon trails**: host-driven trails and blade swipes (`tfxTrailStyleID`, `tfxTrailID`) plus authored library `[trail]` descriptors (`tfx_CreateTrailStyleFromLibrary`) simulated with the `tfx_trail_compute` shader and hot-reloaded via `tfx_RefreshLibrary`.
* **Rich emission types**: Point, Area (with optional seamless **wrap-to-area** scrolling boxes), Line, Ellipse, Disc, Cylinder, Icosphere, Path (Catmull-Rom splines), Bitmap (spawn maps), Other Emitter, Spawn on Ribbon, and User spawn callbacks. Supports grid spawning and stepped angle distributions (Sequential, Ping Pong, Shuffled).
* **Emitter & global stage forces**: per-emitter forces (wind, attract/repel, vortex with fluctuation, shockwave, simplex/curl/value noise) with falloff graphs in world, effect, or emitter space, plus **global stage forces** (`tfx_AddGlobalForce`, `tfx_TriggerGlobalForce`) affecting all emitters on a stage.
* **GPU particle simulation**: Point, User, Area, Ellipse, Disc, Cylinder, and Line emitters set to Run on GPU generate and simulate directly in `Shaders/timelinefx.slang`, emitter forces included, writing into the shared instance buffer. Custom Slang `ITfxParticleUpdate` and `ITfxParticleSpawn` hooks let you add custom forces, collisions, or spawn placement without forking the shader.
* **User spawn locations**: share a single running effect across fleets of ships, projectiles, or torches by adding, moving, rotating, pausing, and removing locations by id, each with independent life, size, velocity, spin, and intensity multipliers.
* **Effect templates & runtime overrides**: tweak graphs, spawn amounts, emitter toggles, hue shifts, and callbacks on reusable templates without modifying the base library.
* **Baked `.tfxsd` sprite data & bookends**: pre-bake billboard and ribbon effects for GPU compute playback with up to ~90% frame compression and smooth compute interpolation. Looping baked animations support **animation bookends** (seamless warm-up, steady-state loop, and play-out via `tfx_SoftExpireAnimation` and `tfx_SkipAnimationWarmup`).
* **Culling & approximate bounds**: per-effect approximate bounds (`tfx_GetEffectApproximateBounds`), **near-camera fade**, and stage/animation culling callbacks (`tfx_SetStageCullCallback`, `tfx_SetAnimationManagerCullCallback`).
* **Hot reload & DLL reload**: `tfx_RefreshLibrary` diffs and updates a library on disk in place while effects are running; `tfx_RefreshShape` reloads a single image; `tfx_GetContext` / `tfx_SetContext` and `tfx_SuspendTimelineFX` / `tfx_ResumeTimelineFX` support live DLL reloads.
* **Bookmarks, warmup & fixed substeps**: time game events off authored markers with `tfx_IsBookmarkCrossed`, pre-simulate steady-state effects with warmup, and step hitches cleanly with `tfx_UpdateStageSubSteps`.
* **Layers, sort keys & lighting**: layer-major instance buffers (`tfx_GetInstanceBufferByLayer`, `tfx_GetNextInstanceKeyRange`), sort keys (`tfx_SetEffectSortKey`), opaque depth-writing cutout layers, lit layers (directional + ambient shading), multiply/subtract/absorb blend modes, and auxiliary `[shape_map]` slots.
* **RGBA16F color ramps & compressed shapes**: heat response baked directly into half-float ramps, plus PNG and mipmapped block-compressed KTX2 (BC4, BC5, BC7) shapes.
* **Seeded determinism & Tracy profiling**: deterministic seeded RNG across thread counts, plus optional [Tracy](https://github.com/wolfpld/tracy) zones via `tfxTRACY`.

## Examples

The [implementations](implementations) folder has minimal, self-contained examples covering **8 graphics API backends** over one shared renderer-agnostic layer (`tfx_impl_common`) that plays CPU particles, ribbons, GPU-simulated particles, and baked `.tfxsd` playback (see [implementations/README.md](implementations/README.md) for setup order, frame loop, and porting checklist):

* `example_win32_dx11` — Direct3D 11 (Windows)
* `example_win32_dx12` — Direct3D 12 (Windows)
* `example_glfw_vulkan` — Vulkan (Windows, Linux, macOS via MoltenVK)
* `example_glfw_opengl` — OpenGL 4.3 (Windows, Linux)
* `example_glfw_webgpu` — WebGPU native via Dawn/wgpu (Windows, Linux, macOS)
* `example_emscripten_webgpu` — WebGPU in the browser via Emscripten
* `example_sdl3_gpu` — SDL3 GPU (cross-platform)
* `example_glfw_metal` — Metal (macOS)

### Ecosystem & Language Bindings

* [**timelinefx-web**](https://github.com/peterigz/timelinefx-web) — TypeScript + WASM SIMD128 WebGPU runtime and Three.js (`WebGPURenderer`) integration (`timelinefx-web/webgpu`, `timelinefx-web/three`).

There are also fuller examples in [Zest](https://github.com/peterigz/zest) under `examples/SDL2`:
* `zest-timelinefx` — updating and drawing live simulated effects.
* `zest-timelinefx-c` — the same scene using the C API.
* `zest-timelinefx-particle-techniques` — the same effects drawn three ways: pre-baked compute playback, CPU simulation, and GPU simulation.
* `zest-timelinefx-reload` — running TimelineFX inside a hot-reloaded DLL while the simulation stays alive.
