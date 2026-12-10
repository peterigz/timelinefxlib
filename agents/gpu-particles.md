# GPU particles: checks for agents

timelinefx.h is the reference (its "GPU particle simulation" notes and each function's comment). This file only holds
what to print, how to read it and the mistakes that cost the most time.

**First:** read the log for lines starting `TimelineFX tip:`. Each one prints once, names the effect or emitter, and
says what to change. If the host has no console, route them to its log with `tfx_SetPrintCallback`.

## Print the stage

After a second or two of updates, straight after a frame's `tfx_GetGPUParticleFrame`. The unfetched count is in ticks,
so printing between updating and fetching shows a false `Unfetched:` line whenever a frame runs more than 2:

```c
tfx_PrintStage(stage);
```

`tfx_DescribeStage` writes the same text into a buffer you supply, `tfx_GetStageDiagnostics` returns it as a struct, and
`tfx_GetGPUParticleStats` returns just the GPU numbers. `tfx_GetEffectGPUParticleStats(stage, effect)` gives the same numbers
for one effect's rings. To see what a library contains (which emitters are GPU, ring sizes, layers, single shot amounts,
global forces, bookmarks, approximate bounds, shapes, and which effects need spawn locations) call `tfx_PrintLibrary(library)`.
Warmup (`warmup_time` or `tfx_AdvanceEffectTime`) also works on Run on GPU emitters: particles warm up on the CPU and hand
off to their GPU rings in frame-width age buckets on the first normal update.

## Reading it

| You see | It means | Do |
| --- | --- | --- |
| Rings allocated but `estimated_live_particles` 0, or a `No spawn locations right now` line | The effect isn't spawning. Usually it spawns at user spawn locations and has none | `tfx_AddSpawnLocation` (see user-spawn-locations.md) |
| `blocked_emitters` > 0, or a `Blocked:` line | The pool was too full to give the emitter a ring, so it spawns nothing | Size the pool from `tfx_SetTemplateGPUCapacityForLocations`, below |
| `dropped_spawns` > 0, or a `Dropping spawns:` line | The emitter's ring is too small for how many locations overlap (including transient bursts whose particles live in the ring for `max_life` ms, or `life`/`amount` multipliers > 1.0), or for how long the updates are when the line names an update length. A line that says the ring was set with `tfx_SetTemplateEmitterGPUCapacity` means that capacity is shared by every location playing | A larger location count in `tfx_SetTemplateGPUCapacityForLocations`, `tfx_SetGPUSizingUpdateRate` for slow or single call catch-up updates, or a larger `tfx_SetTemplateEmitterGPUCapacity` |
| An `Unfetched:` line, or `unfetched_gpu_updates` climbing | The host updates the stage without calling `tfx_GetGPUParticleFrame` | Fetch and dispatch on every frame the stage updated |
| `slots_in_use` well above `estimated_live_particles` | Normal: a dead particle keeps its slot until every particle spawned in the same tick has died | Nothing. Compare `estimated_live_particles` with the CPU, never `slots_in_use` |
| A `Library ... tfxErrorCode_` line | The library loaded with problems. `file_version_out_of_date` alone isn't one: the library loaded fine | Re-save it in the editor |

## Sizing the pool

Three quantities, in particles:
- **Ring capacity:** what one emitter instance can hold. Every spawn location of that effect shares it.
- **Pool slots:** a ring capacity rounded up the way the pool hands it out.
- **`gpu_particle_capacity`:** the pool, in slots.

A slot is 112 bytes of GPU memory (`tfx_GetGPUParticleBufferSizes` has the exact pool size), and `tfx_PrintLibrary` and
`tfx_DescribeStage` print each ring and the pool in MB. Every location spawns the effect's full amount, so an effect
authored for one location needs its rings times the location count: scale its amount graphs down with
`tfx_ScaleTemplateEmitterGraph` before sizing a fleet, and the ring follows them.

Every Run on GPU emitter instance gets a fixed ring, sized by default for one spawn location. For an effect that plays
at several locations at once, in this order:

```c
//0. If the game updates slower than 60 times a second, or catches up in one tfx_UpdateStage call
tfx_SetGPUSizingUpdateRate(20.f);
//1. Create the templates and customise their amounts (tfx_SetTemplateSingleSpawnAmount and the rest)
//2. Size for how many locations play at once: one location's play time over how often you add one
tfxU32 overlap = (tfxU32)(tfx_GetEffectLifetime(effect_template) / milliseconds_between_locations) + 1;
stage_info.gpu_particle_capacity += tfx_SetTemplateGPUCapacityForLocations(effect_template, overlap);
//3. Then tfx_SetTemplateEmitterGPUCapacity for any one emitter that needs a different ring
//4. ...the same for every template, then tfx_CreateStage(stage_info)
```

`tfx_SetTemplateGPUCapacityForLocations` stores the location count, so an amount you change after it is still followed.
Rings are fixed when an effect is added, so change amounts before adding the effect. Note that `tfxSpawnLocationAdd_transient`
locations recycle after one update, while the particles they spawned stay in the ring for `max_life` ms: size N for the
total bursts whose particles overlap over `max_life` (`ceil(max_life / ms_between_bursts)`), not just the number attached
on one tick. Likewise, if you raise `tfx_SetEffectAmountMultiplier`, `tfx_SetEffectLifeMultiplier`, or per-location `life`
multipliers above `1.0` at runtime (for example a weather storm preset at `1.75x`), those extra or longer-lived particles
share the same fixed ring: size the template for `ceil(max_locations * max_amount_multiplier * max_life_multiplier)` in
`tfx_SetTemplateGPUCapacityForLocations` (or raise the ring with `tfx_SetTemplateEmitterGPUCapacity`). If you set a capacity
on one emitter in step 3, take the template's slots from `tfx_GetTemplateGPUPoolSlots` afterwards instead of the earlier return.

The return is already rounded the way the pool hands out rings, so the sum fits exactly. Don't add up
`tfx_GetEmitterGPUCapacity` yourself, which misses the rounding.

Capacities are sized for 60 updates a second unless `tfx_SetGPUSizingUpdateRate` says otherwise. A slot is held for its
particle's life plus up to one update, and an update's spawns all arrive at once, so slower updates need bigger rings. A
catch-up done as one `tfx_UpdateStage(stage, tick * 3)` call counts as a 20 updates a second update for this, at any
length up to `max_frame_length` (240 ms), which cuts every update for spawning and motion alike.
`tfx_UpdateStageSubSteps` steps are an update each, so catching up that way needs no extra room. Set the rate to the
slowest you'll see before step 2. Sizing a template records the rate on it, so its rings stay the size you added up even
if the rate changes before the effect is added.

## Template paths

Every `tfx_SetTemplate*` and `tfx_*TemplateEmitter` function takes `"Effect/Emitter"` or `tfx_GetDescriptorPath(emitter)`,
so walking `tfx_GetDescriptorChild` over a template's effect and passing each child's path works. A path that isn't in
the template prints a tip with a valid example, then asserts. `tfx_GetEmitterFromTemplate` checks a path without
asserting.

## Is it the effect or the integration?

`tfx_SetStageGPUSimulation(stage, false)`, then `tfx_ClearStage` and add the effects again (running effects keep the
simulation they started with). Still missing on the CPU: the effect isn't spawning, see above. Appears on the CPU: the
problem is in the host's upload, dispatches or instance ranges. Go through the GPU particles part of the porting
checklist in implementations/README.md.

## Run on GPU emitters that run on the CPU anyway

`tfx_PrintLibrary` prints `Run on GPU but runs on the CPU because ...` for these: other emitters spawn from them, or
their particles are relative and their effect doesn't spawn at user spawn locations. Every Run on GPU emitter also runs
on the CPU when the stage has no `gpu_particle_capacity` (there's a tip for that), while the stage records sprite data,
and while `tfx_SetStageGPUSimulation` has it off.
