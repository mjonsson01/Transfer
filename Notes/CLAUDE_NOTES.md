# Transfer: Claude handoff notes

**Fresh Claude session, on any device: read this whole file, then `Notes/REWORK.txt`, before doing anything.**
This folder is the only memory that travels between machines (Claude's own memory is per-device).
Physics work also has its own reference: `Notes/PHYSICS_REQUIREMENTS.md`.

Last cleanup: 2026-12-04, on macOS. Finished work was cut down to one line each; the full history of every entry is in
git (`git log -p -- Notes/CLAUDE_NOTES.md`). master is at `9438798` (PR 42). Current branch: `PersistentVelocityArrows`.

---

## 1. Working with Marco (READ FIRST)

**Rules**
- The codebase is **READ-ONLY**. Write only inside `Notes/` unless Marco *explicitly* says to change repo files ("apply these changes", "finish applying").
  Permission is per request, not standing. Since 2026-10-09 he often asks Claude to apply changes directly; the default is still
  walkthrough (he types).
- Never hand over a patch to apply blindly. Marco said: "I won't apply a patch blindly like that. Walk me through it."
  Explain every change: what, why, and how it connects to what he already knows.
- Keep `Notes/REWORK.txt` current. Format: `[BUG]` / `[REFACTOR]` / `[PERFORMANCE UPDATE]`, then function, then file, then about one sentence.
  When Marco reports an item fixed, DELETE it (reword if only partly fixed). Also prune items whose code no longer exists.
- Keep THIS file current the same way: open work in section 5, finished work as one line (details belong in git).
- Verify before presenting: build the game and tests, run clang-format / clang-tidy on touched files, and for physics changes run
  `Scripts/Apple/CheckDeterminism.sh` (a MATCH, or `update` after an intended physics change).
  - A scratch copy of the repo is still useful for risky experiments: rsync it (excluding build dirs, Notes and .git), configure with
    `-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=<repo>/build-tests/_deps/googletest-src`.
  - Windows: the scratchpad path is too long for MSBuild (MAX_PATH 260) -> `subst Q: <scratchpad>` and build in `Q:\...`, then `subst Q: /D`.
  - The FontAtlas tests check metrics only, not pixels: passing tests do NOT prove text renders.
  - Don't describe on-screen or camera behavior as fact without running it (Marco caught a wrong code-reading claim once).
- Ask when a design choice is genuinely his (widget behavior, look, placement). Don't guess at it.
- His eye judges visuals; the scorecard only catches regressions (it once rated the worse-looking version better).
- Stay on typical use cases: no worst-case experiment sprees, few runs, step back early.

**Who he is and how he learns**
- Marco is a self-described novice C++ developer. He built Transfer himself; it's a passion project he intends to **ship on Steam**,
  and he won't settle for incomplete. Judge advice by what gets it shipped.
- It's an educational project: quiz him on his own code, explain the *why*, and grade answers honestly
  (e.g. "mostly right, but ..."). He likes being quizzed and asks for brutal grading.
- **Walkthrough mode**: design the header together, then HE types the code (typing, not pasting, is how he learns it).
  Give code in parts with "things to notice", review what he typed, then give him tests to write from a table of
  name / steps / expectations. Ask one quiz per step.
- He pushes back, and he's often right. Concede clearly when he is right.

**Code style he wants**
- Readability first: plain, explicit code over clever code. No variadic templates, perfect forwarding or `std::optional`
  (use a named sentinel: `static constexpr int NO_OPTION = -1;`). Explain any new syntax piece by piece.
- Short comments that explain the non-obvious *why* (not paragraphs). A rule shared between two places is written on both sides
  (e.g. the VisorView <-> shader numbers, the temperature colors in the shader <-> VisorKeyConstants.hpp).
- Named aliases for callbacks (`using UIAction = std::function<void()>;`), named setters (`setOnClick`), and
  **create -> configure -> hand over** (`make_unique`, setters, then `addChild(std::move(ptr))`).
- One source of truth: derive values instead of storing copies (widgets pull their values every frame through sources).
- US English everywhere (center, color, behavior).

**Naming (clang-tidy `readability-identifier-naming`, config in `Transfer/src/.clang-tidy`)**
- All of Transfer/src passes clang-format and clang-tidy since 2026-12-04 (naming + include-cleaner). Keep it that way.
- Types, namespaces and enum values: PascalCase. Methods and functions: camelBack. Locals, params and public struct fields:
  snake_case. Private/protected members: `m_snake_case`. Constants: UPPER_SNAKE.
- Files: `// File: <path>` header, `#pragma once`, then import groups `// Custom Imports`, `// SDL Imports`, `// Standard Library Imports`.
- Older notes (and git history) use pre-2026-12-04 names (netForce, isForceStatic, SetPlaying...).

---

## 2. Repo, build, test, tools

- Repo: `github.com/mjonsson01/Transfer`. Work happens on topic branches merged into master by PR.
  C++20, CMake with GLOB_RECURSE (new files are picked up automatically), SDL3 + SDL_GPU + SDL3_ttf.
- `Transfer/src/` = game + `DynamoEngine/`. Targets: `DynamoEngine` (static lib), `TransferLib` (static lib: all game code
  but main.cpp), `TransferGame` (exe: main.cpp + Windows .rc, links TransferLib). New game files need no CMake edits.
  **The engine must never include game code**; `DynamoEngineTests` links the engine alone, so it fails to link if it does
  (checked 2026-12-15 by a temporary probe).
- **Scripts: `Scripts/Windows/*.bat` and `Scripts/Apple/*.sh`** (`Scripts/README.md` is the user guide). Each `cd`s to the repo root itself.
  - `SetupDependencies` (once after cloning) fills gitignored `ThirdParty/`: SDL3 3.4.16, SDL3_ttf 3.2.2, SDL_shadercross at commit
    1ff05bec... (built from source; slow), nlohmann/json 3.12.0 (header only, pinned by commit 55f93686...).
    Stable SDL only (an odd minor like 3.5.x is a prerelease).
- Third-party licenses ship in `Transfer/Assets/Licenses/` (index: THIRD_PARTY_LICENSES.txt). A new dependency needs its license
  text there. CHECK before release: the year in FreeType's credit line (2025 was assumed).
  - `MakeTransfer [debug|release|clean]` lints (SKIP_TIDY=1 skips), **compiles HLSL** with `ThirdParty/ShaderCross/bin/shadercross`
    (Mac -> .msl, Windows -> .spv, into Transfer/Assets/Shaders), then builds `build/`. **Only this recompiles shaders**; new shaders
    must be listed in BOTH scripts.
  - `RunTests [ctest args]`: googletest via FetchContent, own dir `build-tests/`. Two binaries: `DynamoEngineTests`
    (Tests/DynamoEngine, 175) and `TransferTests` (Tests/Game, links TransferLib, 28); 203 pass (2026-12-15). A new test
    folder needs a `transfer_add_test_binary` call. Windows .bat change untested.
  - `TidyEngine`: clang-tidy over the engine only (VS Code checks everything).
  - `CheckDeterminism [nobuild|update]`: builds Release, runs `--determinism-check`, diffs against
    `Notes/determinism_check_mac.txt`. The Windows .bat is still untested. Reference refreshed 2026-12-15 (commit after
    6d62b0a) as the baseline for the refactor: every refactor step must MATCH it.
- All build scripts compile in parallel (`--parallel <core count>`; MSVC also gets `/MP` in CMakeLists). Windows untested.
- Quick incremental build: `cmake --build build -j12`.
- Harnesses (real PhysicsSystem, no GPU): `Notes/drafts/Harnesses/` (README = build recipe + what each checks). GOTCHA: .gitignore
  ignores `Notes/drafts/`, so only force-added files travel between machines.
- Mac packaging: Release `TransferGame.app` with SDL dylibs in Contents/Frameworks, ad-hoc signed LAST by the SignAppBundle target
  (after CopyAssets), on every build.
  Copy each dylib TO its install name (`IMPORTED_SONAME_RELEASE`), not the real file name. Still arm64-only.
- `.vscode/c_cpp_properties.json` is GENERATED by CMake on configure; hand edits are lost.
- Docs: `PythonScripts/create_docs.py` regenerates `Documentation/class_map.md` + `structure.txt` (stale; rerun it).
- Git gotcha: restaging on Windows drops the Mac scripts' executable bit -> `git update-index --chmod=+x Scripts/Apple/*.sh`.
- Mac: Xcode.app is installed (Instruments/xctrace available). `sample <process name> 10 -file profile.txt` needs the game running.

---

## 3. Architecture (current)

**Source layout**
```
Transfer/src/
  main.cpp                (--determinism-check runs Core/DeterminismCheck)
  Core/              Game, GameState, UIState, PhysicsThread, DeterminismCheck
  Systems/
    Physics/         PhysicsSystem, TrajectoryPrediction.cpp, VelocityVerletIntegration, Thermodynamics, UniverseState,
                     Trajectories, SpawnSettings, GravitationalBody(+Pair), FragmentLayout, UniformParticleGrid
    Rendering/       RenderSystem, GPUTypes, CameraData, TwinklingStars
    Input/           InputSystem, PlayerInput
    Audio/           AudioSystem, MusicModeEnum, SoundEffect
  Camera/            CameraState, CameraTransform, CameraLimits
  Player/            Player, Starship
  Scenes/            TransferScenes, SpawnPresetBar, VisorKey, ColorKey (the color-scale struct VisorKey draws)
  Constants/         ALL game constants, in subfolders named like the source folders; every file named <Topic>Constants
                     (singular topic). One topic per file, and each code file includes only the ones it uses.
    Core/            FeatureToggle, WindowControl, RenderTiming, SimulationSpeed, Profiler
    Camera/          Camera
    Physics/         PhysicsTiming, GlobalForce (G; electrostatics later), Collision, Heat, Fragment, Trajectory,
                     GravBodyLimit, CollidableObject
    Rendering/       GPUBufferSize, StarLayer
    Player/          Starship (class constants moved out get a class prefix: STARSHIP_DRY_MASS)
    Scenes/          UIColor (the game UI palette, by role), UserGravBodySpawnPreset, SpawnPresetBar, VisorKey
    Levels/          LevelFile
  Utilities/         CustomMathUtilities, SystemPathUtility
  HLSL/, DynamoEngine/ (incl. Math/DeterministicMath, Threading/WorkerPool, Debug/FrameProfiler, Physics/Collision2D)
```

**Threads**
- Physics runs on its own thread (`Core/PhysicsThread`): it owns the live UniverseState, takes frame requests + commands (spawns, undo,
  universe edits) under a mutex, ticks at 120 Hz x speed (backlog capped at MAX_PHYSICS_BACKLOG_TICKS = 8, extra time dropped =
  slow motion), and publishes a copy. The main thread swaps in the newest published universe each frame (3 buffers rotate).
- Inside a tick, per-body loops (Verlet, debris gravity, walls, cooling) run on `WorkerPool` (PHYSICS_HELPER_THREADS = 3); each item
  only writes itself, so results don't depend on the split. The debris pair pass is still single-threaded (the main cost).
- Trajectory lines and the placement preview run on the main thread with a second PhysicsSystem.

**Determinism (rule: identical results on Mac and Windows)**
- `-ffp-contract=off` / `/fp:precise`; deterministic sin/cos/cbrt (DynamoEngine/Math/DeterministicMath); randomness is hashed from
  UniverseState::random_seed + tick + body data (DeterministicRandom.hpp), never a shared generator.
- Verify with CheckDeterminism after any physics change.

**Game loop** (`Core/Game.cpp`): input -> requests to physics -> take the newest universe -> audio -> trajectories -> render ->
`scenes.applyPendingSwitch()` -> frame limiter.

**Input**: SDL events -> `DynamoEngine::SDLInputIntake` -> `InputState` -> **UI first** (`updateSceneUI` gives a `UIInputResult`;
a release on the UI spawns nothing) -> game side writes `PlayerInput` (ShipControls, spawn aim, one-frame commands).
All key bindings live in `translateGameInputs` (makes rebinding easy later).
Keys: Esc pause, Delete undo newest spawn (Shift+Delete clears), W/S throttle, A/D turn, P planning, I trace (planning),
1-4 spawn presets (tap loads, 2 s hold saves), Tab visor, F3 hitboxes, F4/F5 profilers, arrows pan, wheel zoom,
left/right release spawn planet/cluster, Shift = give it velocity.

**Scenes**: engine `SceneManager` with deferred switches. Game scenes (TransferScenes.cpp): StartMenu, Game, Pause, TestVisual
(the "Collision Box" test sandbox: a box with width/height sliders, reflective walls). Pause returns to the scene that was paused.

**Engine UI** (`DynamoEngine/UI/`): `UIElement` tree with placement, layers and z-order; `UIRoot` scales the 1280 x 720 design space
to fit any window (`fitScale` = min of width and height ratios); sandbox UI drawn at 80%. Widgets: UILabel, UIButton, UICheckbox,
UISlider (value source, steps), UIDropdown, UIRow/UIColumn (UIColumn lives in UIRow.hpp).
The UI handles the LEFT button only (see open threads).

**Rendering**: one unified body pipeline (particles + planets + previews), starship sprite, velocity arrows (spawn aim + every planet
in planning mode), trajectory lines (append-only upload), debug lines, UI. Per-frame uploads use `cycle = true`.

**Visor** (`CameraState::visor_view`, numbers must match the shader's `VIEW_*`): Mass and Temperature are real (temperature = 11
stops from 3 K to 300,000 K in `temperatureColor`, matching VisorKeyConstants.hpp). Check the shader before assuming Realistic / Charge are done.

**Physics summary**
- Velocity Verlet KDK; collisions before integration; gravity planet-planet and particle-planet only (no particle-particle), Plummer softening.
- Debris broadphase: hashed `UniformParticleGrid` (counting sort), particles re-sorted by cell every PARTICLE_SORT_INTERVAL_TICKS (8);
  one sequential debris pair pass per tick with alternating sweep direction.
- Shattering: Vogel-spiral fragments, `min(800, (0.75 R)^2)` particles of radius `0.75 R / sqrt(count)`.
- Particle budget: PARTICLE_COUNT_CAP = 48,000, each planet reserves 800; only player spawns are checked. MACRO_BODY_COUNT_CAP = 60.
- Heat (`Thermodynamics.cpp`): only `has_thermodynamics` bodies change temperature. Impact heat (shatters, merges, bounces),
  conduction between touching bodies, Newton cooling to 3 K (tau = COOLING_SECONDS_PER_RADIUS 6 s per px of radius). Bounciness
  depends on temperature (molten soft, vapor stiff again).
- Planning mode (P): time stops; I traces 180 s of lines for planets + ship (no collisions in the prediction); dragging a spawn shows
  a 30 s placement preview (planets + ship + the new planet, no debris). W/S and A/D still set up the burn, in real time
  (`PhysicsSystem::adjustShipWhilePlanning`, `Starship::turn`; a tick of A/D is bit-identical to before, so determinism holds).
  With no traced lines, a magenta 30 s ship preview (planets + ship, no debris; `updateShipPreviewTrajectory`) shows where the
  held burn goes and restarts on every turn or throttle change. Turning (rotation) now wipes the traced lines, like throttle.
  While a planet is being placed, the ship line comes from the placement preview's own prediction (its ship feels the new
  planet, no extra cost); on release `handOverSpawnPreviewToShipPreview` carries it on and holds it (SPAWN_HANDOVER_SECONDS)
  until the real planet arrives from the physics thread, so the line doesn't snap back for a frame or two.
  Each preview has its own switch in FeatureToggleConstants.hpp: PREVIEW_INTEGRATED_PATH_GRAV_BODY, PREVIEW_INTEGRATED_PATH_SHIP (both true).

---

## 4. Design intent confirmed by Marco (don't argue these away)
- Deterministic CPU physics on Mac + Windows; debris is gameplay. Own solver kept (Soft Step rejected by eye). Slow machine = slow motion.
- Accretion merges keep the heavier body's position; only velocity is updated (momentum-conserving). A merge needs a 10x |mass| ratio
  whatever the signs. Negative-mass merges keep the momentum "rail gun" fling (he likes it); negative mass bounces like normal matter.
- Particles can't accrete (absorb); they can BE accreted. Particles never shatter.
- `DEFAULT_FRAGMENT_COUNT = 800` is fixed on purpose. Culling particles with radius < 1 is intentional.
- Gentle accretion should crumble macro bodies into fragments rather than pop.
- Static = no forces act on it, infinitely heavy in momentum exchanges; only planets can be static; shatter debris of a static body
  is not static. One checkbox = one flag; exclusion rules live in `SpawnSettings::setFlag`.
- Ship: two-way gravity with planets, bounces (never overlaps), no ship-caused shattering, rotation player-only (for now).
- A body without thermodynamics is a "stove": it never changes temperature but heats/cools what it touches. A non-thermo body spawned
  hot stays soft.
- Heating rule for later: heat comes from squeezing that is HAPPENING (infall), never from static pressure.
- Trajectories are drawn in world space (no reference-body frame). The placement preview stays cheap (no debris).
- Pause is a full separate scene (no scene stack for now).
- Mouse is the primary input; keyboard focus (G) is planned. NO controller support planned. Text input will be needed eventually.
- World-space UI wanted later (H): speed readouts on velocity vectors, hover readouts for macro bodies.
- Visor styling: "match the buttons now, style later".

---

## 5. Status and roadmap

**Finished (one line each; details in git history)**
- Engine split (DynamoEngine + googletest), scene system, engine UI widgets, crisp scaled text, UI fits any window shape.
- Build rework (ThirdParty deps on both platforms), Mac packaging, determinism check scripts.
- Planning mode + trajectory tracer + placement preview + time marks + prediction readouts.
- Ship: sprite, polygon hitbox, two-way gravity, bounce collisions, throttle (also adjustable while planning), optional via
  RUN_GAME_WITH_PLAYER_SHIP (currently false).
- Spawning: spawn panel checkboxes (Static, Shatterable, Accretable, Bounce, Ghost, Thermodynamics), temperature slider, cluster
  preview, undo newest spawn, spawn presets on keys 1-4 with a "Spawn Presets" label.
- Physics: UniverseState refactor, physics thread, worker pool, hashed grid + cell sort, deterministic randomness, NaN safety net,
  negative-mass fixes, budget, stacked-body separation, per-body shatter decision.
- Heat: thermodynamics, temperature visor + key (colors rebalanced in PR 42), cooling sped up 2x (2026-12-04).
- Velocity arrows persist on planets in planning mode (2026-12-04).
- Profilers F4 (frame) and F5 (physics, per tick); collision box test sandbox; arrow-key panning.
- Full clang-format + clang-tidy pass over Transfer/src.

**Lessons and gotchas worth keeping**
- Only empty the pending-fragments list where no loop over particles is running (shatters append to `m_pending_fragments`).
- GPU uploads: cycle when rewriting a resource an earlier, possibly unfinished command referenced.
- A leftover member declaration with the same name HIDES a free function inside member functions -> link errors.
- A fixed epsilon only makes sense at a known scale (masses span 1..1e10).
- The push-apart sets previousPosition = position, so the collision box judges sides from positions remembered BEFORE collisions.
- Position-only push-apart doesn't conserve angular momentum and can add energy (lifting overlapping particles for free).
- Dense pile cost is contacts per particle, not the grid: piles are crushed (~34% mean overlap). Cooling a pile crushes it unless
  something else carries the weight. Marco: don't over-tune the compacted fluid case; it's not the typical use case.
- Marco's editor formatter can reflow long trailing comments into code; put comments on their own line above a field.
- Always compute screen/world sizes from HIS screen (MacBook, 1512 x 982 points), not 1920 x 1080. He's on a trackpad.

**Refactor plan (RefactorEffort branch, agreed with Marco 2026-12-16; game first, engine after)**
0. Done: determinism reference refreshed (every step must MATCH it), parallel builds.
1. Done: constants split by topic into Constants/<Folder>/<Topic>Constants.hpp. The .cpp-local constants (~110, most in
   TransferScenes, RenderSystem, StarLayers) move into Constants/ with each system's split (step 3): e.g. RenderSystem's
   trajectory line colors -> Constants/Rendering/TrajectoryLineConstants, its debug overlay colors -> DebugOverlayConstants. Still wide: GravitationalBody.hpp
   (SPAWN_TEMPERATURE), UIState.hpp (TARGET_FPS, SPAWN_PRESET_COUNT, VIEW_DEBUG) and CameraState.hpp (screen size, startup
   zoom) use constants as field defaults, so many files see them: move those defaults into constructors in step 4.
2. Game lint: DONE (uncommitted, 2026-12-16). Shared rules (Transfer/src/.clang-tidy). cmake/Lint.cmake: one build step
   per file (cmake/LintFile.cmake saves output to build/Lint/<Engine|Game>/), Lint target (ALL) prints both summaries via
   cmake/LintSummary.cmake on every build, counted over all saved results. Only changed files re-lint (a header change
   does NOT re-lint the .cpps that include it). TRANSFER_LINT option; MakeTransfer passes SKIP_TIDY through and no
   longer calls TidyEngine (kept for --fix runs). Game defines come from TransferLib. Mac: first full run 5 s, no-change
   build ~1 s. Windows untested. First game findings: 3 unused includes (<algorithm> in Starship.hpp and
   PhysicsSystem.hpp, <random> in RenderSystem.cpp), not fixed yet.
3. System file splits, moves only (bodies unchanged): one naming table per system (old -> new name, one line each) for Marco
   to edit first. PhysicsSystem, then RenderSystem (one file per thing drawn), TransferScenes (one per scene), InputSystem.
4. Readability pass, separate commits from the moves: high-level methods read like a story, one job per function.
5. Boundary rework (new determinism reference; check by eye).
6. Engine cleanup. Includes one widget color theme: UIButton and UIDropdown repeat the same 4 colors, UICheckbox and
   UISlider the same grays (the engine can't use the game's Constants/Scenes/UIColorConstants).
Rules: no enums inside classes; plain math goes into the engine math library (cleaned up in step 6); a question about one
object = a method on it; a system step = a private member; a helper lives in the file of the behavior it serves.
Naming: "particle" = any body in the particle list (user clusters too); "collision debris" only for code that makes
fragments; no "debris" as a synonym (BodyGroup::Debris -> Particles, DebrisContacts -> ParticleContacts, ...).
Boundary design: Boundary = ONE straight edge (start, end, BoundaryContactBehavior { Bounce, Stick }, restitution; Stick
stops the body dead, ignoring restitution; per-side behavior later). Always two-sided (no passing through); judged from
positions remembered at tick start (rememberPositionsAtTickStart, also in prediction ticks; bodies made mid-tick fall
back to previous_position); small rounded corners (BOUNDARY_CORNER_ROUNDING_RADIUS). A list of Boundaries in the
universe; the test scene's box = a builder that writes 4 edges. Functions: resolveAllBoundaryContacts(universe_state,
group) -> resolveGravBodyBoundaryContacts(body, boundaries) -> resolveGravBodyContactWithBoundary(body, boundary), and
resolveShipBoundaryContacts / resolveShipContactWithBoundary. World size moves to UniverseBoundaryConstants (today it's
computed from the display size / MIN_ZOOM; the camera's zoom-out limit should follow from the world instead).

**Open: physics**
- **TRY: alternate the processing order every tick to stop angular spin-up (Marco, 2026-12-15).** Debris-debris contacts
  already alternate (`m_sweep_debris_backward`); macro-macro and macro-particle collisions still run in one fixed order,
  a possible source of a consistent spin bias. Changes the physics: needs a determinism reference update if kept.
- Fluid look: the target is planet collisions of mixed sizes/masses at much higher particle density so they look liquid. Discuss
  general fluid-solver options (see PHYSICS_REQUIREMENTS.md "To build / try"). Debris blob rendering was liked and is parked as a draft.
- Density / speed: thread the debris pair pass (cell coloring or staggered threads), aiming for 100k particles at 1x. Results must
  not depend on thread timing.
- **REVISIT LATER: pressure-based heating (Marco, 2026-12-04).** Goal: gravity squeezing heats, but never overpowers conduction;
  a self-gravitating clump should slowly warm at its center. A first attempt (insulated cooling + naive debris-debris gravity) was
  reverted: a self-gravitating cluster collapsed then blew apart (likely the known pile explosion). Fix that blow-up first.
- Clumps cool like lone particles (buried particles still radiate), so a shattered planet cools ~38x faster than the planet.
  Make only exposed particles radiate (ties into pressure heating).
- Shatter threshold relative to mutual escape speed (heavy planets that touch shatter from gravity alone; accepted for now).
- Newly spawned bodies skip their first half kick (REWORK item).
- Despawn far-away debris to return particle budget (idea, Marco's call).
- Long term: GPU compute for >500k particles. Agreed shape: write CPU passes as kernels (flat arrays, each pass writes only index i,
  no push_back inside passes, hashed RNG, counting-sort grid, events to an output list), then port kernel by kernel. Open design
  decision (Marco's): hard discs vs MPM-style material. Reference: Grant Kot's Tutti Space Program (C++ MPM on CPU threads).

**Level files (branch JSONFileMgmt, started 2026-12-14)**
- Done: `Levels/LevelFile` saves / loads a whole UniverseState as JSON (nlohmann ordered_json): planets as objects with named flags,
  particles as rows (columns listed in the file), ship, world settings, seed and tick. Bit-exact round trip (Tests/Game).
  48k particles = 8.7 MB, ~70 ms save, ~50 ms load. Forces are NOT saved.
- Done: pause menu Export Level / `< file >` / Import Level (temporary home, Marco 2026-12-14). Files live in the repo's
  `Transfer Levels/` (Marco: never write to ~/Library/Application Support): Exports/ gets `level_<date>_<time>.json`, Imports/ is
  what the chooser lists (refreshed each time the pause menu opens). CMake passes the path as TRANSFER_LEVELS_FOLDER, so it only
  works on a machine with the repo. Import -> PhysicsThread::loadUniverse -> PhysicsSystem::prepareLoadedUniverse (computes forces
  AND resets the debris sort counter + sweep direction, so a level plays the same however long the game ran before), then planning
  mode. GOTCHA: SDL's native Save/Open dialogs (SDL_ShowSaveFileDialog with the game window) never appeared on Marco's Mac and never
  called back; dropped rather than debugged blind.
- Known (Marco 2026-12-14, accepted): the import chooser only re-lists Imports/ when the pause menu opens, so a file added while
  paused shows up after unpausing and pausing again. Fix if it annoys: also re-list on < / > (or a Refresh button).
- Intended (Marco 2026-12-14): two exports in the same second share a name, and the second overwrites the first. Naming the
  export comes with a later feature build for keyboard text input. Exported levels stay in git (no .gitignore entry).
- Next: (1) shipped levels in Assets/Levels + a level picker; (2) level settings beside "universe" (allowed tools, limits, goal) and
  cluster recipes; (3) a real home for export/import (the pause menu is temporary).
- Option if Marco wants files easier to read by hand: write particle rows and [x, y] pairs on one line each (nlohmann's dump(2)
  puts every number on its own line).

**Star field (branch StarFieldUpdates, 2026-12-15)**
- `Systems/Rendering/StarLayers`: 24 thin layers (STAR_LAYER_COUNT), depths evenly from 0.05 (far) to 0.5 (near); every
  setting follows from depth (`makeStarLayer`, constants at the top of StarLayers.cpp). Each layer pans depth x the world on
  screen, and its zoom is STARTUP_ZOOM x (zoom / STARTUP_ZOOM)^depth. Stars have a fixed on-screen size (window points, at
  least 1 pixel radius via the pixel density, soft 1-pixel edge). Zoomed out, a layer would crowd the screen, so it is thinned:
  `starLayerShownShare` = (layer zoom / startup zoom)^(2 x THINNING), THINNING 0.75. Within a layer the stars are sorted
  brightest first, each with an `appear_share`; a star fades in (shrinks and dims, vertex shader) while the shown share grows
  from its appear_share to STAR_FADE_RANGE x that, and only stars that have started are drawn (`starsToDraw`). So zooming in,
  only faint stars appear, one by one, and the on-screen count changes smoothly.
- Tried and dropped (Marco, 2026-12-15): 6 hand-tuned layers read as separate sliding sheets; zoom-in "reveal" layers
  popped, worse with a per-star staggered reveal at random brightness. Zoom smoothing was not the cause. Then 24 layers with
  whole near layers hidden when zoomed out: still popped, measured from Marco's screen recording: zooming in from far out, the
  near layers (the biggest, brightest stars) arrived in ~0.3 s (a zoom gesture crosses a 5x zoom range in well under a second).
  Rule: whatever appears on zoom-in must be faint, and the count on screen must change smoothly.
- Twinkle swings brightness only +-35% around its average (TWINKLE_DEPTH): a full swing made stars vanish and come back.
- Galaxy band: in one far layer (BAND_LAYER), so it moves as one piece. 50 bell-curve clusters, each in one random layer.
- Each layer is one tile repeated forever (the shader wraps it), sized so a tile covers the display at MIN_ZOOM. Layer view centers are state in RenderSystem, moved by the camera's move each frame and wrapped into the tile;
  there is no star clamp. Stars draw first, behind everything physical.
- Each star has a surface temperature (real-sky mix of classes): a tint in Realistic, `temperatureColor` in Temperature, a
  main-sequence mass (~(T/5772)^2.1 solar masses) in Mass, dim grey in Charge. The visor constants and `temperatureColor` live
  in `HLSL/VisorColors.hlsli`, shared with the body shader (both MakeTransfer scripts pass `-I` for it).
- Star positions use hand-made floats from mt19937 (not std::uniform_real_distribution, which differs between Mac and Windows).

**Starship camera (C, 2026-12-15)**: `Camera/ShipCamera`; `InputSystem::updateCamera` toggles `CameraState::follow_ship`,
  `InputSystem::followShip` moves the view. On: the view glides to the ship at the current zoom (the gap between view center
  and ship, `ship_follow_gap`, shrinks with CAMERA_FOLLOW_SMOOTHING_SECONDS), then stays on it exactly. Look-ahead: the view
  leads the ship along its on-screen motion (`ship_lead_points`, screen points: velocity x sim speed x zoom x
  CAMERA_LOOK_AHEAD_SECONDS, capped at CAMERA_MAX_LEAD_SHARE of the half window, eased with CAMERA_LEAD_SMOOTHING_SECONDS).
  GOTCHA: followShip must run AFTER takeUniverseFromPhysics and setAlpha (Game::run calls it right before rendering). Run with
  input (last frame's universe and alpha), the camera trailed the drawn ship by one frame's motion, which varies with how
  ticks land in frames: heavy shake at speed (Marco saw it when throttling and steering).
  Scrolling zooms about the ship; panning (arrows / middle mouse) lets go. Off: the camera stays where it is. A top-left line
  (`UIState::showCameraMessage`, CAMERA_MESSAGE_SECONDS) says "Camera: Starship" / "Camera: Free" / "Camera: no starship".
  OPEN (Marco to decide): the ship outside the world. For now C refuses and a followed ship that leaves drops to Free, both with
  "Camera: Starship out of bounds". Near the world's edge keepViewInsideWorld still wins (the ship sits off center).

**Open: features (let Marco pick the order)**
- **Reset world to its initial state (Marco, 2026-12-16).** Back to how the world was when it was set up, whether from a
  level file or a blank start, including the ship back at its starting position and heading.
- **Collidable objects built from boundaries (Marco, 2026-12-16).** A CollidableObject = a list of Boundaries that join
  end to start into a closed shape, with an ObjectCollisionBehavior (Bounce, Stick, AlwaysPop, AlwaysAbsorb). After the
  boundary rework (refactor plan).
- **Keyboard text input (UI text field):** first use is naming a level export. The engine already forwards SDL text events
  (InputEventType::TextInput); still needed are a text field widget, focus handling, and SDL_StartTextInput / SDL_StopTextInput.
- **Edit bodies in planning mode:** for NEWLY INSTANTIATED bodies only (spawned while planning, not bodies already in the world),
  make the body and its velocity arrow draggable: drag the body to move it, drag the arrow tip to change its velocity, with the
  placement preview / trace updating. Needs a world-space hit test for bodies and arrow tips, a drag state in PlayerInput, a way to
  know which bodies are "new" (e.g. spawned since planning started), and the edit applied by physics (UniverseState stays
  physics-owned; any edit already wipes traced lines). Arrows already persist in planning mode (2026-12-04).
- Better pause menu settings: audio volumes (music / effects), display (window mode, resolution, vsync, target FPS), controls
  reference, maybe a physics speed / quality option.
- Ship sound effects: thrust (looping while held), RCS puffs, impacts (scaled by Starship::lastImpactEnergy), landing / scraping.
- Tutorials: a short guided first run (spawn a body, give it velocity, planning mode, visor, ship).
- Tooltips: hover text on spawn panel sliders / checkboxes, the visor dropdown and the preset bar. Needs an engine hover delay plus a
  tooltip element drawn above everything else.
- Rotation brush: a spawn tool that gives what it creates (or what it paints over) a spin. Exact behavior TBD with Marco.
- Camera: World size as the master setting (zoom-out limited to where the
  world fills the window, star field sized to the world) instead of MIN_ZOOM. Trackpad-native pan/pinch (needs horizontal wheel
  support in the input layer).
- Spawn flag UI: a dropdown of meaningful flag combinations instead of independent checkboxes (decide precedence rules first).
- Ship gameplay: damage from Starship::lastImpactEnergy (needs a threshold: resting reports ~7e6 per tick); fuel + Tsiolkovsky
  (seam = Starship::applyThrust); RCS rotation would mean real angular physics.
- Feedback when a spawn is refused (budget full): sound / flash / text. Level design will set per-level body limits.
- Velocity arrows on fast bodies can get very long: cap their length or scale them separately if it clutters.
- Tuning without recompiling (Marco likes this, later): move feel values (camera times, look-ahead, thrust, UI timings, colors)
  out of the Constants/ headers into a JSON tuning file (nlohmann/json is already in), reloaded on a key press while playing;
  maybe later an F-key debug panel with live sliders (the UI sliders exist). Meanwhile, group related constants (e.g. a
  CameraTuning struct) instead of one flat list. Engine limits (timestep, buffer sizes) stay compiled constants.
- Mark thermo-off bodies visually (e.g. a faint outline).
- Re-trace automatically after a throttle change instead of waiting for I (Marco's call).
- Visor styling: row gaps, a selected-row look, a real "Realistic" coloring, the Charge view.
- E: rebindable keys (action map). G: keyboard focus (Tab will conflict in menus). H: world-anchored UI.

**Open: code health / small fixes**
- Right-click passes through the UI (UIRoot handles LEFT only): right-clicking a checkbox spawns a cluster behind it (REWORK).
- Remove the TEMPORARY F3 camera readout and `CameraState::debug_view_push_back` (TransferScenes.cpp).
- UIColumn into its own file; StarshipVertex's unused `square_size` field.
- R1-R4 rendering into the engine (upload helper, pipeline helper, UIRenderer, RenderContext); SDLContext lifetime fix.
- Profiler: a rolling window if both fast refresh and a meaningful 1% low are wanted.
- REWORK.txt holds the rest (physics refactors, render risks, audio, build/tooling such as Windows setup hardening and Mac arch).

---

## 6. Learning / quiz log (what to revisit)
- Round 1 (2026-09-24, about 46/100). Strong: loop order, softening, momentum conservation. Weak:
  - velocity Verlet KDK order and why symplectic matters
  - where alpha comes from
  - `std::vector` reallocation invalidating references (important)
  - UniformParticleGrid half-stencil (another session wrote it)
  - Tends to answer "what it should do" rather than "what the code does".
- Since then he has understood well:
  - edges vs levels
  - deferred scene switching
  - why `[&x]` vs `[x]` matters (by-value capture freezes the value)
  - `explicit` on one-argument constructors
  - `static_cast` direction (after one slip)
  - `enum class` vs a plain enum in a namespace (type safety vs generic SceneId)
  - override signatures must match the base (unused params)
  - `containsPoint` decides whether a press reaches an element; `onMousePressed`'s return decides whether it stops there
  - ordering bugs (`optionAt` before `m_is_open = false`)
  - threading: mutex + condition variable handoff, published slot, why physics limits spawn rate (2026-12-04 Q&A)
- 2026-09-28/29 build work: understood the 0xc0000135 DLL error and why Windows vs Mac `--parallel` differed. "Why cap jobs at
  RAM/2 too": mostly right; missed that the OS needs RAM too, and that CPU count bounds speed while RAM bounds safety.
  Still open, never answered: why `NO_DEFAULT_PATH`; what happens if the DLL copy goes AFTER gtest_discover_tests; why
  `if errorlevel 1` rather than `if %ERRORLEVEL% NEQ 0` inside a () block.
- Test-writing habits taught: use fixture helpers instead of hand-computed coordinates; `EXPECT_EQ(a, b)` rather than `EXPECT_TRUE(a == b)`
  (the failure prints both values); one assertion per promise in the test name; break the code on purpose and watch the test go red.
- 2026-10-09 quizzes: spiral of death ~5/10 (the backlog is DROPPED, not spread; missed the snowball). Approaching speed ~8/10
  (a dot product is a scalar). isMarkedForDeletion break 10/10. Dispatcher vs handleAccretion 8/10. +1 in buffer size 5/10 (it's
  the preview body). Budget arithmetic 9/10. Doubling loop 6/10 (the start value isn't a run).
- Open quiz: what the ship would look like zoomed in vs out without the mipmap generation call.
