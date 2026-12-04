# Materials, heat and phases: implementation plan

Status: IMPLEMENTED (2026-12-03, branch ParticleHydroDynamicsAttempt, not committed yet). Steps 1 to 7 are in
the code; step 7's Windows gate and the visual checks are Marco's. Where the code differs from the plan below,
"As built" wins.

Scope (Marco): materials Rock, Metal, Water and Hydrogen (the generic gas), kept separate from the states of matter
(solid, liquid, gas; plasma later), so any material can spawn in any state. Phase changes driven by temperature,
fluid terms for liquids and gases, "promotion" of frozen material into solid bodies, kinetic energy turning into heat
(only with thermodynamics on), heat lost to space, and a temperature visor that shows the ranges clearly. Lighting
and blackbody glow come much later.

## As built (differences from the plan)

- **No bounce heating.** Gate 5.3 failed: a resting Rock pile warmed ~62 K and stayed there (solver jitter above
  `MIN_SHATTER_SPEED` heating every tick). Raising the floor to 4 ticks changed nothing, because `MIN_SHATTER_SPEED`
  already sets the floor in that scene. So the plan's last fallback: heat comes from shatters and accretion only.
  `addBounceHeat`, `HEAT_FLOOR_GRAVITY_TICKS` and decision 8 are gone. Pile after the change: 3 K (PASS).
- **No new F5 rows.** The physics overlay is already at `MAX_PROFILER_LINES` (18); "Heat & phases" and "Promotion"
  run inside the tick and are cheap (promotion runs every 60 ticks, only with 50+ fused particles).
- **The visor dropdown sits beside the profiler, not above it.** The second spawn-panel row took the 44 px the
  profiler column needed; the static_assert in TransferScenes.cpp caught it.
- **Identity gate values changed with Marco's `ELASTIC_RESTITUTION = 0.98`:** benchmark checksum
  `945BEF8604BAEE15` (was `C30B53DD209B4B89`). The default path was checked against a HEAD build with the same
  constants: identical. `Notes/determinism_check_mac.txt` now includes scene 7 and 0.98.
- **Temperature view colors (Marco, 2026-12-03):** blue at 3 K, white at 300 K, bright red at 3000 K and above,
  blended in log10(K) (`temperatureColor` in UnifiedGravBody.frag.hlsl), instead of 4.2's eight stops. Obvious
  over physical.
- **Visor key** (Marco): Scenes/VisorKey.cpp draws the Mass and Temperature scales under the visor dropdown (its
  colors must match the shader; engine gained `UIGeometryBuilder::addHorizontalGradient`). Gases are translucent in
  the realistic view only, so hot rock vapor reads full red in the temperature view.
- **Thermal harness** (`Notes/drafts/Harnesses/thermal_harness.cpp`, one run): Water freezes in 7.5 s, Rock in
  9.8 s, both promote into one body; resting pile 3 K; Rock planets at 3000 px/s reach 1400 K with 0% liquid.
  Melting on impact needs about 3700+ px/s, or a higher `IMPACT_HEAT_SHARE` (tuning, Marco's call).

---

## 1. Decisions

1. **Materials and states of matter are separate.** `Material` (Rock, Metal, Water, Hydrogen) is what a body is
   made of; `Phase` (Solid, Liquid, Gas) is its state, and every material can be in every state. Ice is solid Water,
   lava is liquid Rock, steam is gaseous Water. Hydrogen is the generic gas: it melts at 14 K and boils at 20 K, so
   it's a gas at any everyday temperature, with no special case in the code.
   - Adding a material later: one enum value, one table row, one color row in the shader.
   - Plasma (stars) is a fourth phase later; the GPU packing already has room for it.
2. **The stored state is heat energy, not temperature.** `GravitationalBody::temperature` becomes `heat` (J per kg,
   counted from 0 K). Temperature is computed from heat whenever it's needed (decisions, conduction, the visor).
   Why: melting and freezing take energy (latent heat) while the temperature stays put. With heat as the state,
   that works with no extra variable: a freezing liquid sits at its melting point while it gives the latent heat
   away, and energy is conserved through every phase change. Phases are still "decided by temperature" in every
   way that's visible; only the plateau at the melting and boiling points needs the extra resolution.
3. **Phase changes finish only when the latent heat is fully paid.** A solid becomes liquid once fully melted, a
   liquid becomes solid once fully frozen (same for boiling and condensing). The phase is stored, so a body sitting
   on the plateau can't flicker between phases: the whole latent heat is the hysteresis band, with no extra
   constant.
4. **The careful liquid-to-solid transition:** while a liquid gives away its latent heat it thickens. Its viscosity
   ramps from the material's liquid viscosity (fully melted) to `SLUSH_VISCOSITY` (about to freeze), so lava and
   water turn to slush and stop flowing before they become solid. The switch to solid then happens on material
   that's already almost rigid, so it's invisible.
5. **One "Thermodynamics" switch per spawn.** Off (the default): heat and phase never change; the body keeps the
   temperature and phase it spawned with (water stays water forever). On: impacts heat it, touching bodies share
   heat, it cools to space, and its phase follows its heat. Fragments, and bodies promoted from particles, inherit
   the switch.
6. **Units:** for heat, 1 px = 1 m and 1 mass unit = 1 kg. Kinetic energy ½mv² is then in joules, and specific
   heats and latent heats are real-world values (J/(kg K), J/kg).
7. **Where heat comes from (thermodynamics on):** only impacts.
   - Bounces: the kinetic energy a bounce removes, counting only the part of the closing speed above a floor.
     (Removed when built, see "As built".)
   - Shatters: `IMPACT_HEAT_SHARE` of the impact energy, spread over the fragments, most near the impact point.
   - Accretion: the energy a merge removes.
   - Viscosity and gas pressure make no heat (in our piles, viscous heating would mostly turn solver jitter into
     heat).
8. **The heating floor** (dropped with bounce heating): a bounce heats only from the part of its closing speed
   above the larger of `MIN_SHATTER_SPEED` and the speed gravity adds in `HEAT_FLOOR_GRAVITY_TICKS` ticks. Without
   it, debris resting on a heavy planet (gravity adds ~8,000 px/s per tick at a 1e10 planet's surface) would heat up
   every tick and boil away.
9. **Heat moves only between two bodies that both have thermodynamics** (conduction between touching particles).
   **Heat loss:** Newton cooling toward `SPACE_TEMPERATURE` (3 K). The cooling time grows with radius (big bodies
   keep their heat longer).
10. **Solids keep today's contacts unchanged** (the same `ELASTIC_RESTITUTION`, push and code path). With every body
    Rock and thermodynamics off, the simulation stays bit-identical to today. Several gates check this.
11. **Liquids:** today's hard contacts (they keep liquids from compressing), plus low restitution, viscosity and
    cohesion with liquid neighbors up to `FLUID_REACH` times their touching distance.
12. **Gases:** no hard contacts between gas particles. Instead they get a soft pressure push that grows with
    temperature, plus a little viscosity. Gas against non-gas uses hard contacts with no bounce.
13. **Fused particles and promotion.** A particle that freezes from a liquid (with thermodynamics) is *fused*: it
    keeps sticking (slush viscosity plus cohesion) to fused neighbors of its material. Every
    `PROMOTION_INTERVAL_TICKS`, a touching group of at least `PROMOTION_MIN_PARTICLES` fused particles of one
    material becomes one solid macro body: an "ice shard", a rock chunk, a new moon from a planet collision. Mass,
    momentum and heat are conserved. Loose rubble (never melted) never promotes. The cap is `MAX_MACRO_BODIES` (25);
    groups that don't fit stay as fused particles.
14. **GravitationalBody stays 144 bytes.** The four new one-byte fields fill padding the struct already has, and a
    `static_assert` keeps it that way (40 extra bytes once cost a third of the particle budget).
15. **Rendering:**
    - Material and phase travel to the GPU as one **matter byte**, `material × 4 + phase`, in bits 16 to 23 of the
      vertex `flags` (bits 0 to 15 are the 16 property bools, all used). The vertex layout doesn't change, the
      shader gets both back with a divide and a remainder, and the byte is also the index into its color table.
      Room for 64 materials and 4 phases (plasma included).
    - Temperature view: a color scale on log(temperature) with stops at the temperatures that matter (water
      freezing and boiling, rock and metal melting).
    - Realistic view: a color per material and phase. Gases are translucent in every view.
16. **UI:** a second row in the spawn panel's Global section: a Material dropdown, a State dropdown (both opening
    upward, a small engine change) and a Thermodynamics checkbox. The spawn temperature comes from the material's
    table row for that state (ice at 250 K, water at 293 K, steam at 400 K).

---

## 2. Data model

### 2.1 New files: `Transfer/src/Systems/Physics/Materials.hpp` / `.cpp`

Pure data and pure functions. No includes from the game, so the unit tests can build it alone.

```cpp
// What a body is made of. For heat: 1 px = 1 m and 1 mass unit = 1 kg, so heat is in J/kg and the specific and
// latent heats below are real-world values. Adding a material: a value here, a row in MATERIAL_TABLE (Materials.cpp)
// and a color row in UnifiedGravBody.frag.hlsl. The numbers must match the shader.
enum class Material : uint8_t
{
    Rock = 0,
    Metal = 1,
    Water = 2,
    Hydrogen = 3, // the generic gas (a gas above 20 K)
};
constexpr int MATERIAL_COUNT = 4;

// The state of matter: every material can be in every phase. The numbers must match the shader.
enum class Phase : uint8_t
{
    Solid = 0,
    Liquid = 1,
    Gas = 2,
    // Plasma = 3 later (stars): PHASE_SLOTS already has room for it
};
constexpr int PHASE_COUNT = 3;
constexpr int PHASE_SLOTS = 4; // phases the GPU's matter byte has room for (packMatter)

struct MaterialProperties
{
    const char* name;                // the spawn panel's text
    double specific_heat;            // J to warm 1 kg by 1 K (one value for every phase)
    double melting_point;            // K
    double boiling_point;            // K
    double melting_heat;             // J per kg absorbed while melting, given back while freezing
    double boiling_heat;             // J per kg absorbed while boiling, given back while condensing
    double liquid_viscosity;         // share of two neighboring liquid particles' relative velocity removed per tick
    double liquid_cohesion;          // px/s^2 pulling two nearly touching liquid particles together
    double solid_spawn_temperature;  // K when spawned as a solid
    double liquid_spawn_temperature; // K when spawned as a liquid
    double gas_spawn_temperature;    // K when spawned as a gas
};

const MaterialProperties& materialProperties(Material material);
const char* phaseName(Phase phase); // "Solid", "Liquid", "Gas" (the spawn panel's text)

// Temperature in K of a body of `material` holding `heat` J/kg
double temperatureFromHeat(Material material, double heat);
// The heat that gives `temperature` in `phase` (spawning: the temperature must suit the phase)
double heatAtTemperature(Material material, Phase phase, double temperature);
// While melting or freezing: how much of the melting heat the body holds (0 = none, 1 = fully melted)
double meltedShare(Material material, double heat);
// The phase after the heat changed: a change finishes only once its latent heat is fully paid (Decisions 3)
Phase phaseAfterHeatChange(Material material, Phase phase, double heat);
// The temperature a body of `material` spawns with in `phase` (always inside that phase's range)
double spawnTemperature(Material material, Phase phase);

// Material and phase in one byte for the GPU: bits 16 to 23 of UnifiedBodyVertex::flags. The byte is also the index
// into the shader's color table. Must match UnifiedGravBody.frag.hlsl.
inline uint32_t packMatter(Material material, Phase phase)
{
    return static_cast<uint32_t>(material) * PHASE_SLOTS + static_cast<uint32_t>(phase);
}

// A particle that feels fluid forces at all: liquid, gas, or fused (the grid and the pair pass both use it)
inline bool feelsFluidForces(Phase phase, bool is_fused)
{
    return phase != Phase::Solid || is_fused;
}
```

`Materials.cpp` (the table is `static const MaterialProperties MATERIAL_TABLE[MATERIAL_COUNT]`, in Material order;
`materialProperties` returns `MATERIAL_TABLE[static_cast<int>(material)]`):

```cpp
// The heat at the edges of the melting and boiling plateaus
struct HeatBands
{
    double melt_start; // reaches the melting point
    double melt_end;   // fully melted
    double boil_start; // reaches the boiling point
    double boil_end;   // fully boiled
};

static HeatBands heatBands(const MaterialProperties& properties)
{
    HeatBands bands;
    bands.melt_start = properties.specific_heat * properties.melting_point;
    bands.melt_end = bands.melt_start + properties.melting_heat;
    bands.boil_start = bands.melt_end + properties.specific_heat * (properties.boiling_point - properties.melting_point);
    bands.boil_end = bands.boil_start + properties.boiling_heat;
    return bands;
}

double temperatureFromHeat(Material material, double heat)
{
    const MaterialProperties& properties = materialProperties(material);
    HeatBands bands = heatBands(properties);
    if (heat <= bands.melt_start)
    {
        return heat / properties.specific_heat;
    }
    if (heat < bands.melt_end)
    {
        return properties.melting_point; // melting or freezing
    }
    if (heat <= bands.boil_start)
    {
        return properties.melting_point + (heat - bands.melt_end) / properties.specific_heat;
    }
    if (heat < bands.boil_end)
    {
        return properties.boiling_point; // boiling or condensing
    }
    return properties.boiling_point + (heat - bands.boil_end) / properties.specific_heat;
}

double heatAtTemperature(Material material, Phase phase, double temperature)
{
    const MaterialProperties& properties = materialProperties(material);
    HeatBands bands = heatBands(properties);
    if (phase == Phase::Solid)
    {
        return properties.specific_heat * temperature;
    }
    if (phase == Phase::Liquid)
    {
        return bands.melt_end + properties.specific_heat * (temperature - properties.melting_point);
    }
    return bands.boil_end + properties.specific_heat * (temperature - properties.boiling_point);
}

double meltedShare(Material material, double heat)
{
    const MaterialProperties& properties = materialProperties(material);
    double share = (heat - heatBands(properties).melt_start) / properties.melting_heat;
    return std::clamp(share, 0.0, 1.0);
}

Phase phaseAfterHeatChange(Material material, Phase phase, double heat)
{
    HeatBands bands = heatBands(materialProperties(material));
    if (phase == Phase::Solid)
    {
        if (heat >= bands.boil_end)
        {
            return Phase::Gas; // a huge impact can skip the liquid
        }
        if (heat >= bands.melt_end)
        {
            return Phase::Liquid;
        }
        return Phase::Solid;
    }
    if (phase == Phase::Liquid)
    {
        if (heat >= bands.boil_end)
        {
            return Phase::Gas;
        }
        if (heat <= bands.melt_start)
        {
            return Phase::Solid;
        }
        return Phase::Liquid;
    }
    // Gas
    if (heat <= bands.melt_start)
    {
        return Phase::Solid;
    }
    if (heat <= bands.boil_start)
    {
        return Phase::Liquid;
    }
    return Phase::Gas;
}

double spawnTemperature(Material material, Phase phase)
{
    const MaterialProperties& properties = materialProperties(material);
    if (phase == Phase::Solid)
    {
        return properties.solid_spawn_temperature;
    }
    if (phase == Phase::Liquid)
    {
        return properties.liquid_spawn_temperature;
    }
    return properties.gas_spawn_temperature;
}
```

The material table (game values, roughly basalt, iron and water; tune by eye):

| Material | specific heat | melts at | boils at | melting heat | boiling heat | liquid viscosity | liquid cohesion |
|---|---|---|---|---|---|---|---|
| Rock | 1000 | 1400 K | 3000 K | 400,000 | 6,000,000 | 0.10 | 3000 |
| Metal | 450 | 1811 K | 3134 K | 247,000 | 6,090,000 | 0.02 | 5000 |
| Water | 4186 | 273.15 K | 373.15 K | 334,000 | 2,260,000 | 0.01 | 2000 |
| Hydrogen | 14300 | 14 K | 20 K | 58,000 | 446,000 | 0.005 | 500 |

Spawn temperatures (the rest of each row). The default spawn is Rock, Solid.

| Material | Solid | Liquid | Gas |
|---|---|---|---|
| Rock | 250 K | 1700 K (lava) | 3500 K (rock vapor) |
| Metal | 250 K | 2100 K | 3500 K |
| Water | 250 K (ice) | 293 K | 400 K (steam) |
| Hydrogen | 10 K | 17 K | 300 K |

### 2.2 `GravitationalBody.hpp`

- `double temperature = 0.0; // Kelvin` becomes
  `double heat = 0.0; // J per kg, counted from 0 K: temperature and phase come from it (Materials.hpp)`.
- Four new fields, placed where the padding is (byte offsets measured today: `isTransient` 128, padding 129 to 131,
  `lifetime` 132, `isMarkedForPromotion` 137, padding 138 to 139):

```cpp
    bool isTransient = false; // (existing)
    // What it's made of (Materials.hpp). These three and isFused fill padding the struct already had (the
    // static_assert below)
    Material material = Material::Rock;
    Phase phase = Phase::Solid;
    bool hasThermodynamics = false; // its heat changes: impacts heat it, touching bodies share heat, it cools to space
    Uint32 lifetime = 0;            // (existing)
    bool isMarkedForDeletion = false;  // (existing)
    bool isMarkedForPromotion = false; // (existing, the old oversized-particle promotion)
    bool isFused = false; // froze from a liquid: sticks to fused neighbors of its material, and can promote with them
    int macroIdentifier = -1; // (existing)
```

- The old `isGas` flag (marked unused) stays unused: a gas is now `phase == Phase::Gas`.
- After the struct:
  `static_assert(sizeof(GravitationalBody) == 144, "GravitationalBody grew: every byte slows the debris pair pass");`
- `operator<<`: print `heat`, the temperature from it, the material, the phase, `hasThermodynamics` and `isFused`.
- Every body built without the spawn panel (test scenes, harnesses) is Rock, Solid, 0 K, thermodynamics off: it
  behaves exactly as today.

### 2.3 Fragments inherit (`FragmentLayout.cpp`, `layOutAndPopulateFragments`)

Add `p.material = body.material; p.phase = body.phase; p.heat = body.heat; p.hasThermodynamics =
body.hasThermodynamics;` (`isFused` stays false).

---

## 3. Spawning and UI

### 3.1 `SpawnSettings`

- New fields: `Material material = Material::Rock;`, `Phase phase = Phase::Solid;` and
  `bool has_thermodynamics = false;`.
- `SpawnFlag::Thermodynamics`: works with every other flag (`setFlag` switches nothing else off).
- New free function in `SpawnSettings.hpp/.cpp` (it includes GravitationalBody.hpp):

```cpp
// Sets the body's material, phase, heat and thermodynamics from the spawn panel's choices
void applySpawnMaterial(const SpawnSettings& settings, GravitationalBody& body);
```

It sets `material`, `phase`, `heat = heatAtTemperature(material, phase, spawnTemperature(material, phase))` and
`hasThermodynamics`.

### 3.2 Call sites

- `populateSpawnedBodyProperties` (PhysicsSystem.cpp) calls `applySpawnMaterial`. That covers planets, clusters
  (their template body, then layOutAndPopulateFragments copies it) and `makeSpawnPreviewBody`.
- `RenderSystem::appendPreviewBodies` builds its preview body by hand: add `applySpawnMaterial(spawn_settings,
  preview_body);` after the radius line, so previews show the material's color.

### 3.3 Spawn panel (`TransferScenes.cpp`, `addSandboxUI`)

- The Global section gets a second row: `[Material dropdown][State dropdown][Thermodynamics checkbox]`.
  - Material is 260 wide like the visor dropdown ("Material: Hydrogen" is as long as "Visor: Temperature"); State
    is 200, like a checkbox ("State: Liquid").
  - The row is 684 wide (260 + 12 + 200 + 12 + 200), 60 more than the first row, so the panel grows from 1076 to
    1136 (the screen is 1280). A third section still won't fit.
  - `SPAWN_PANEL_CHECKBOX_ROWS = 2`.
- Material dropdown: `UIDropdown("Material", labels)`, with `materialProperties(m).name` for each of the
  `MATERIAL_COUNT` materials.
  - `setOnOptionChosen`: `spawn_settings.material = static_cast<Material>(index)`.
  - `setSelectionSource`: reads it back.
- State dropdown: `UIDropdown("State", labels)` with `phaseName` for the `PHASE_COUNT` phases, wired the same way to
  `spawn_settings.phase`.
- Both lists open upward and draw in the Overlay layer, so while open they cover the first row and the sliders.
- Checkbox: `addSpawnCheckbox(row, "Thermodynamics", spawn_settings, SpawnFlag::Thermodynamics)`. If the label
  doesn't fit the 164 px label area, use "Thermo".

### 3.4 Engine: `UIDropdown` opens upward (the panel sits at the bottom of the screen)

- `enum class DropdownDirection { Down, Up };` and `void setOpenDirection(DropdownDirection direction)`, default
  Down.
- In `optionRect`, Up means `row_y = m_rect.y - m_rect.h * (option_index + 1)` (option 0 right above the button).
- Unit test in `Test_UIWidgets.cpp`: with Up, the option rows sit above the button, and clicking one selects it.

---

## 4. Rendering

### 4.1 `GravitationalBody::toUnifiedVertex`

- `v.temperature = static_cast<float>(temperatureFromHeat(material, heat));`
- `f |= packMatter(material, phase) << VERTEX_MATTER_SHIFT;`
- GPUTypes.hpp, next to `UnifiedBodyVertex`: `constexpr uint32_t VERTEX_MATTER_SHIFT = 16; // must match the
  shader`. The comment on `flags` becomes "bits 0 to 15: property bools; 16 to 23: the matter byte (packMatter);
  24 to 31: free".

### 4.2 `UnifiedGravBody.frag.hlsl`

- Decode, with constants that "must match Materials.hpp / GPUTypes.hpp":

```hlsl
static const uint VERTEX_MATTER_SHIFT = 16;
static const uint PHASE_SLOTS = 4;
static const uint PHASE_GAS = 2;

uint matter = (input.flags >> VERTEX_MATTER_SHIFT) & 0xFF;
uint phase = matter % PHASE_SLOTS; // (material is matter / PHASE_SLOTS, when a view needs it)
```
- **Temperature view:** a straight-line blend in log10(T) between these stops (clamped at both ends). Each stop
  marks a range you can read off the colors:

| K | color | why there |
|---|---|---|
| 3 | (0.05, 0.00, 0.25) indigo | space |
| 100 | (0.20, 0.20, 1.00) blue | deep cold |
| 273 | (0.00, 0.85, 1.00) cyan | water freezes |
| 373 | (0.20, 1.00, 0.30) green | water boils |
| 1000 | (1.00, 1.00, 0.20) yellow | hot rock |
| 1600 | (1.00, 0.55, 0.00) orange | rock and metal melt (1400 / 1811) |
| 3000 | (1.00, 0.10, 0.05) red | rock and metal boil |
| 6000 | (1.00, 1.00, 1.00) white | beyond |

- **Realistic view** (replaces the flat green): `MATTER_COLORS[matter]`, a `static const float3` table with one row
  of `PHASE_SLOTS` colors per material, in Material order. The plasma slot is white until plasma exists.

| Material | Solid | Liquid | Gas |
|---|---|---|---|
| Rock | (0.45, 0.40, 0.35) | (1.00, 0.45, 0.10) | (0.70, 0.55, 0.45) |
| Metal | (0.70, 0.72, 0.75) | (1.00, 0.80, 0.40) | (0.80, 0.75, 0.65) |
| Water | (0.85, 0.95, 1.00) | (0.15, 0.40, 1.00) | (0.90, 0.92, 0.95) |
| Hydrogen | (0.90, 0.92, 1.00) | (0.70, 0.80, 1.00) | (0.75, 0.80, 1.00) |

- **Opacity:** `phase == PHASE_GAS` → `color.a *= 0.4` in every view (it adds to the existing ghost and preview
  rule).
- After shader edits, run `Scripts/Apple/MakeTransfer.sh` so the shaders recompile.

---

## 5. Physics

### 5.1 Tick order (`advanceUniverseState`)

```
sort debris, remember box sides, collisions (planets, planet-debris, ship), box, ship input
integrateUniversePhysics      (debris pair pass: fluid forces, contacts, bounce heat, conduction)
updateHeatAndPhases           (NEW: cooling, then each body's phase follows its heat)
promoteFusedSolids            (NEW: every PROMOTION_INTERVAL_TICKS)
cleanupGravBodies
```

Trajectory predictions only run the integrator, so they never touch heat (planning mode stops time anyway).

### 5.2 Helpers (new files `Transfer/src/Systems/Physics/MaterialPhysics.hpp` / `.cpp`)

Everything in section 5 lives here; PhysicsSystem.cpp only gains the call sites (the game sources are globbed, so
CMake picks the new files up on its own).
- `MaterialPhysics.hpp` declares the free functions PhysicsSystem.cpp calls: `addHeat`, `addBounceHeat`,
  `isFluidContact`, `fluidRestitution`, `feelFluidForces`, `applyFluidForces` and `conductHeat`.
- `MaterialPhysics.cpp` also defines the new PhysicsSystem methods `updateHeatAndPhases` and `promoteFusedSolids`
  (the TrajectoryPrediction.cpp pattern), plus the `static` helpers only it uses: `accelerationSize`,
  `heatingFloorSpeed`, `viscosityOf` and `coolAndUpdatePhase`.

```cpp
// Size of a body's acceleration from the last force update (netForce still holds it while contacts are resolved)
static double accelerationSize(const GravitationalBody& body)
{
    return (body.netForce * body.invMass).magnitude();
}

// Adds `energy` joules to a body with thermodynamics (heat is per kg, and uses the size of the mass)
void addHeat(GravitationalBody& body, double energy)
{
    if (!body.hasThermodynamics || firstWithinEpsilonOfSecond(body.mass, 0.0))
    {
        return;
    }
    body.heat += energy / std::abs(body.mass);
}

// Only the part of a closing speed above this makes heat (Decisions 8)
static double heatingFloorSpeed(const GravitationalBody& a, const GravitationalBody& b)
{
    double gravity = std::max(accelerationSize(a), accelerationSize(b));
    return std::max(MIN_SHATTER_SPEED, HEAT_FLOOR_GRAVITY_TICKS * gravity * PHYSICS_TIME_STEP);
}

// A bounce that kept `restitution` (true restitution) of `closing_speed`: half the energy above the floor to each
void addBounceHeat(GravitationalBody& a, GravitationalBody& b, double reduced_mass, double closing_speed,
                   double restitution)
{
    if (!a.hasThermodynamics && !b.hasThermodynamics)
    {
        return; // skips the square roots in heatingFloorSpeed: thermodynamics off costs nothing here
    }
    double heating_speed = closing_speed - heatingFloorSpeed(a, b);
    if (heating_speed <= 0.0)
    {
        return;
    }
    double energy = 0.5 * reduced_mass * (1.0 - restitution * restitution) * heating_speed * heating_speed;
    addHeat(a, 0.5 * energy);
    addHeat(b, 0.5 * energy);
}
```

### 5.3 Contacts (`handleElasticCollisions`)

New helpers (MaterialPhysics.cpp):

```cpp
// A contact with a liquid or gas in it bounces with that phase's restitution; solid on solid keeps today's bounce
bool isFluidContact(const GravitationalBody& a, const GravitationalBody& b)
{
    return a.phase != Phase::Solid || b.phase != Phase::Solid;
}
// The true restitution of a fluid contact (gas wins over liquid)
double fluidRestitution(const GravitationalBody& a, const GravitationalBody& b)
{
    if (a.phase == Phase::Gas || b.phase == Phase::Gas)
    {
        return GAS_RESTITUTION;
    }
    return LIQUID_RESTITUTION;
}
```

- **Both dynamic (the general branch).** Today it multiplies the elastic change by `ELASTIC_RESTITUTION`, whose true
  restitution is 2 × factor − 1.
  - `double bounce_factor = ELASTIC_RESTITUTION;`
  - For a fluid contact, `bounce_factor = (1.0 + fluidRestitution(...)) / 2.0;`
  - Use `bounce_factor` in the two velocity lines.
  - Then `addBounceHeat(smaller, larger, reduced_mass, closing_speed, 2.0 * bounce_factor - 1.0)`, with
    `reduced_mass = m_smaller * m_larger / (m_smaller + m_larger)` (the abs masses the branch already computes).
- **One static body.** `double restitution = ELASTIC_RESTITUTION;`, or `fluidRestitution` for a fluid contact. Use
  it in the velocity line, then (inside the same `v_n < 0.0` block)
  `addBounceHeat(dyn, stat, std::abs(dyn.mass), -v_n, restitution)`.
- The general branch's heat call goes inside its `closing_speed > 0.0` block, after the velocities are set.
- Both static: unchanged.

Solid on solid takes exactly today's path, so default scenes stay bit-identical.

### 5.4 Shatter heat (`handleDynamicCollision`, shatter branch)

```cpp
double m_l = std::abs(lighter.mass);
double m_h = std::abs(heavier.mass);
double impact_energy = 0.5 * (m_l * m_h / (m_l + m_h)) * collisionInfo.absNormalSpeed * collisionInfo.absNormalSpeed;
double heat_per_body = 0.5 * IMPACT_HEAT_SHARE * impact_energy; // half to each body
```

- A shattering body passes `heat_per_body` to `substituteWithParticlesFromImpact` (new last parameter
  `double heat_energy`).
- A body that stays whole calls `addHeat(body, heat_per_body)`.
- The accretion crumble path passes 0.

In `substituteWithParticlesFromImpact`, after the masses are renormalized:

```cpp
// The impact's heat (thermodynamics only): the most per kg at the impact point, IMPACT_HEAT_FAR_SIDE_SHARE of that
// on the far side
if (original_body.hasThermodynamics && heat_energy > 0.0)
{
    double total_weight = 0.0;
    for (size_t i = start_index; i < fragments_out.size(); ++i)
    {
        double t = std::clamp((fragments_out[i].position - impactPoint).magnitude() / (2.0 * R), 0.0, 1.0);
        total_weight += std::abs(fragments_out[i].mass) * (1.0 - (1.0 - IMPACT_HEAT_FAR_SIDE_SHARE) * t);
    }
    for (size_t i = start_index; i < fragments_out.size(); ++i)
    {
        double t = std::clamp((fragments_out[i].position - impactPoint).magnitude() / (2.0 * R), 0.0, 1.0);
        fragments_out[i].heat += heat_energy * (1.0 - (1.0 - IMPACT_HEAT_FAR_SIDE_SHARE) * t) / total_weight;
    }
}
```

(Fragment k gets `heat_energy × weight_k / total_weight` joules, which is `heat_energy × (1 − 0.9 t) / total_weight`
per kg.) Fragment phases update in that tick's `updateHeatAndPhases`. That's how a rock planet collision melts near
the impact while the far side stays solid.

### 5.5 Accretion heat (`handleAccretion`, before the velocity update)

```cpp
if (heavier.hasThermodynamics)
{
    double m_h = std::abs(heavier.mass);
    double m_l = std::abs(lighter.mass);
    double closing_speed = (heavier.velocity - lighter.velocity).magnitude();
    double merge_energy = 0.5 * (m_h * m_l / (m_h + m_l)) * closing_speed * closing_speed;
    heavier.heat = (m_h * heavier.heat + m_l * lighter.heat + merge_energy) / (m_h + m_l);
}
```

The heavier body keeps its material. Averaging heat across materials is an approximation, fine for small absorbed
bodies.

### 5.6 Debris pair pass: fluid forces and conduction

- `handleParticleParticleCollisions` and `resolveContactsOfParticle` gain a `double time_step` parameter;
  `integrateStep` passes its own.
- The candidate loop in `resolveContactsOfParticle` becomes (new lines marked NEW):

```cpp
        if (!particles[j].isCollidable || particles[j].isMarkedForDeletion)
        {
            continue;
        }

        // NEW: fluid forces reach past touching, so they come before the touching test
        if (feelFluidForces(particles[i], particles[j]))
        {
            applyFluidForces(particles[i], particles[j], time_step);
            if (particles[i].phase == Phase::Gas && particles[j].phase == Phase::Gas)
            {
                continue; // gas never has hard contacts with gas
            }
        }

        CollisionInfo collision_info = getCollisionInfo(particles[i], particles[j]);
        if (!collision_info.shouldCollide)
        {
            continue;
        }

        GravitationalBodyPair grav_body_pair = pickMassPair(particles[i], particles[j]);
        handleDynamicCollision(grav_body_pair, collision_info, universe_state);

        // NEW: touching bodies share heat (skipped if the contact absorbed or shattered one of them)
        if (particles[i].hasThermodynamics && particles[j].hasThermodynamics && !particles[i].isMarkedForDeletion &&
            !particles[j].isMarkedForDeletion)
        {
            conductHeat(particles[i], particles[j], time_step);
        }

        // particles[i] may have just been absorbed: it's gone, so it can't hit anything else this tick
        if (particles[i].isMarkedForDeletion)
        {
            return;
        }
```

- Indexing `particles[...]` stays safe: shatters put fragments in `m_pending_fragments`, so the list never
  reallocates during the pass.
- Two gas particles never conduct (they skip the touching path); each cools to space on its own.

```cpp
// Liquid with liquid, gas with gas, and fused with fused (same material) feel each other's fluid forces
bool feelFluidForces(const GravitationalBody& a, const GravitationalBody& b)
{
    if (a.phase == Phase::Liquid && b.phase == Phase::Liquid)
    {
        return true;
    }
    if (a.phase == Phase::Gas && b.phase == Phase::Gas)
    {
        return true;
    }
    return a.isFused && b.isFused && a.material == b.material;
}

// A particle's share of relative velocity removed per tick: thickens from the liquid's own value to SLUSH_VISCOSITY
// while it freezes (Decisions 4)
static double viscosityOf(const GravitationalBody& body)
{
    if (body.phase == Phase::Gas)
    {
        return GAS_VISCOSITY;
    }
    if (body.isFused)
    {
        return SLUSH_VISCOSITY;
    }
    double melted = meltedShare(body.material, body.heat);
    double liquid = materialProperties(body.material).liquid_viscosity;
    return SLUSH_VISCOSITY + (liquid - SLUSH_VISCOSITY) * melted;
}

// Viscosity, then cohesion (liquids, fused) or pressure (gases), as equal and opposite momentum changes. Full
// strength while touching, fading to nothing at FLUID_REACH times the touching distance.
void applyFluidForces(GravitationalBody& a, GravitationalBody& b, double time_step)
{
    double touching = a.radius + b.radius;
    double reach = FLUID_REACH * touching;
    DynamoEngine::Vector2D offset = b.position - a.position;
    if (offset.squareMagnitude() >= reach * reach)
    {
        return;
    }
    double m_a = std::abs(a.mass);
    double m_b = std::abs(b.mass);
    if (firstWithinEpsilonOfSecond(m_a, 0.0) || firstWithinEpsilonOfSecond(m_b, 0.0))
    {
        return;
    }
    double reduced_mass = m_a * m_b / (m_a + m_b);
    double distance = offset.magnitude();
    double strength = std::clamp((reach - distance) / (reach - touching), 0.0, 1.0);
    double tick_share = time_step * INV_PHYSICS_TIME_STEP; // 1 with one debris step per tick

    // Momentum that moves from b to a
    double viscosity = 0.5 * (viscosityOf(a) + viscosityOf(b)) * tick_share;
    DynamoEngine::Vector2D impulse = (b.velocity - a.velocity) * (reduced_mass * viscosity * strength);

    if (distance > 1e-8)
    {
        DynamoEngine::Vector2D a_to_b = offset / distance;
        if (a.phase == Phase::Gas)
        {
            // Pressure: pushes apart, harder the hotter and the closer they are
            double temperature = 0.5 * (temperatureFromHeat(a.material, a.heat) + temperatureFromHeat(b.material, b.heat));
            double push_speed = GAS_PRESSURE_PER_KELVIN * temperature * (1.0 - distance / reach) * time_step;
            impulse -= a_to_b * (reduced_mass * push_speed);
        }
        else if (distance > touching)
        {
            // Cohesion: pulls separated neighbors back together (surface tension: droplets, not spray)
            double cohesion = 0.5 * (materialProperties(a.material).liquid_cohesion +
                                     materialProperties(b.material).liquid_cohesion);
            impulse += a_to_b * (reduced_mass * cohesion * strength * time_step);
        }
    }
    a.velocity += impulse / m_a;
    b.velocity -= impulse / m_b;
}

// Touching bodies move CONDUCTION_SHARE_PER_TICK of the way to a shared temperature (energy is moved, never made)
void conductHeat(GravitationalBody& a, GravitationalBody& b, double time_step)
{
    double m_a = std::abs(a.mass);
    double m_b = std::abs(b.mass);
    double capacity_a = m_a * materialProperties(a.material).specific_heat;
    double capacity_b = m_b * materialProperties(b.material).specific_heat;
    double temperature_gap = temperatureFromHeat(a.material, a.heat) - temperatureFromHeat(b.material, b.heat);
    double share = CONDUCTION_SHARE_PER_TICK * time_step * INV_PHYSICS_TIME_STEP;
    double energy = share * temperature_gap * capacity_a * capacity_b / (capacity_a + capacity_b);
    a.heat -= energy / m_a;
    b.heat += energy / m_b;
}
```

(Zero masses never reach `conductHeat`: cleanup deletes zero-mass particles, and `getCollisionInfo` contacts need
a mass.)

### 5.7 Grid reach (`UniformParticleGrid::chooseCellSize`)

The cell must be as wide as the farthest pair interaction. `largest_radius` becomes `largest_reach` (same 0.5
floor): the max over all particles of `radius × (feelsFluidForces(phase, isFused) ? FLUID_REACH : 1.0)`, then
`m_cell_size = 2.0 * largest_reach`. With no fluids the cell size is unchanged, so default scenes stay
bit-identical. With fluids, candidates grow about 1.56x (1.25²).

### 5.8 Cooling and phases (`updateHeatAndPhases`, once per tick)

```cpp
// A body with thermodynamics loses heat to space (Newton cooling, slower for bigger bodies), then its phase follows
// its heat. A particle that freezes from a liquid becomes fused.
static void coolAndUpdatePhase(GravitationalBody& body)
{
    if (!body.hasThermodynamics)
    {
        return;
    }
    double temperature = temperatureFromHeat(body.material, body.heat);
    if (temperature > SPACE_TEMPERATURE && body.radius > 0.0)
    {
        double share = std::min(1.0, PHYSICS_TIME_STEP / (COOLING_SECONDS_PER_RADIUS * body.radius));
        body.heat -= materialProperties(body.material).specific_heat * (temperature - SPACE_TEMPERATURE) * share;
    }
    Phase new_phase = phaseAfterHeatChange(body.material, body.phase, body.heat);
    if (body.isParticle && body.phase == Phase::Liquid && new_phase == Phase::Solid)
    {
        body.isFused = true;
    }
    if (new_phase != Phase::Solid)
    {
        body.isFused = false;
    }
    body.phase = new_phase;
}
```

- Macro bodies: a plain loop.
- Particles: `m_worker_pool.runInChunks` (each particle only changes itself, so results are bit-identical for any
  thread count).
- New F5 row: "Heat & phases".

Expected feel with the starting constants (particle radius 2.5 px, so 20 s cooling time):
- Thermo liquid Water reaches 273 K in about 1.5 s, freezes over about 6 s, then is ice.
- Thermo liquid Rock (1700 K) reaches 1400 K in about 4 s, then stays slushy for about 6 s.
- Thermo Hydrogen gas (300 K) cools to 20 K in about 55 s, condenses over about 35 s, and is ice within 20 s more.
- A 100 px planet's cooling time is 800 s.

### 5.9 Promotion (`promoteFusedSolids`)

Every `PROMOTION_INTERVAL_TICKS` ticks (`tick_count % PROMOTION_INTERVAL_TICKS == 0`):

1. Count fused particles; if there are fewer than `PROMOTION_MIN_PARTICLES`, return (the usual case, which costs one
   scan).
2. `particleGrid.build(particles)`. The next pair pass rebuilds it anyway.
3. **Union-find** over pairs from `queryCandidates`.
   - Join i and j when both are fused, solid and the same material, their masses have the same sign, and their
     distance is under `FLUID_REACH × (r_i + r_j)`.
   - Joining hangs the larger root index under the smaller, so groups don't depend on order.
   - Members: `m_group_parent` (`std::vector<uint32_t>`, reused).
4. Count each root's members. Walk the roots in index order. A root with at least `PROMOTION_MIN_PARTICLES` members
   promotes if both hold:
   - `macro_bodies.size() < MAX_MACRO_BODIES`
   - `potentialParticleCount(u) + DEFAULT_FRAGMENT_COUNT <= MAX_LIVE_PARTICLES + group_size + freed` (the budget:
     the new body may shatter later into `DEFAULT_FRAGMENT_COUNT`, and the group's particles leave). `freed` counts
     the members of groups already promoted in this pass: marked particles still count as live until cleanup.
     This keeps the particle budget's guarantee, which so far relied on promotion being off (CLAUDE_NOTES 5).
5. **The new macro body**, accumulated in one pass over the group's members:
   - `mass` = Σ m; `invMass` = 1 / mass
   - `position`, `previousPosition` and `velocity`: mass-weighted averages
   - `netForce` and `prevForce`: sums
   - `radius` = sqrt(Σ r²): the same disc area as its particles, so no pop (deliberately not accretion's cube-root
     law, which would draw it at about half that size)
   - `heat` = mass-weighted average; `material` = the group's; `phase` = Solid; `hasThermodynamics` = true
   - `isAccretable`, `isBounce` and `isCollidable` copied from the root particle (a Bounce cluster stays bouncy);
     `isMacro`, `isShatterable` (an ice shard can break again) and `isPlanet` = true; everything else default
   - `macroIdentifier` = the root particle's, so Delete removes it together with the cluster it came from
6. Mark the members `isMarkedForDeletion`; cleanup removes them.
7. New F5 row: "Promotion".

The old `promoteOversizedParticles` and `isMarkedForPromotion` stay as they are (still unused).

---

## 6. Constants (`PhysicsConstants.hpp`, new blocks "Heat and phases" and "Liquids and gases")

These are starting values: tune them by eye.

| Constant | Value | Meaning |
|---|---|---|
| `SPACE_TEMPERATURE` | 3.0 | K that bodies with thermodynamics cool toward |
| `COOLING_SECONDS_PER_RADIUS` | 8.0 | cooling time (losing ~63% of the gap to space) per px of radius |
| `CONDUCTION_SHARE_PER_TICK` | 0.02 | how far two touching bodies move toward a shared temperature per tick |
| `IMPACT_HEAT_SHARE` | 0.5 | share of a shattering impact's energy that becomes heat |
| `IMPACT_HEAT_FAR_SIDE_SHARE` | 0.1 | heat per kg on a shattered body's far side, relative to the impact point |
| `HEAT_FLOOR_GRAVITY_TICKS` | 2.0 | closing speed gravity adds in this many ticks never makes heat |
| `FLUID_REACH` | 1.25 | fluid forces reach this many times the touching distance |
| `LIQUID_RESTITUTION` | 0.1 | true restitution of contacts with a liquid |
| `GAS_RESTITUTION` | 0.0 | true restitution of contacts with a gas |
| `SLUSH_VISCOSITY` | 0.5 | viscosity of a liquid about to freeze, and of fused particles |
| `GAS_VISCOSITY` | 0.01 | viscosity between gas particles |
| `GAS_PRESSURE_PER_KELVIN` | 10.0 | px/s² of push per K between two gas particles on top of each other |
| `PROMOTION_MIN_PARTICLES` | 50 | smallest fused group that becomes a solid body |
| `PROMOTION_INTERVAL_TICKS` | 60 | how often promotion looks for groups |

`MIN_SHATTER_SPEED` is reused as the minimum heating speed. No existing constant changes.

---

## 7. Implementation steps and gates

The **identity gate** (used below) has three parts:
- `Scripts/Apple/CheckDeterminism.sh` reports MATCH against the current reference.
- `sh Notes/drafts/Harnesses/run_compacted_fluid_benchmark.sh 25000` gives checksum `C30B53DD209B4B89` (today's
  value).
- `Scripts/Apple/RunTests.sh` passes.

It proves the default path (Rock, thermodynamics off) didn't change.

1. **Data model.**
   - Work: Materials.hpp/.cpp; the GravitationalBody fields and static_assert; fragments inherit;
     SpawnSettings fields and `applySpawnMaterial`; `toUnifiedVertex` (temperature from heat, flags bits).
   - Add `Transfer/src/Systems/Physics/Materials.cpp` to the TransferTests sources in CMakeLists.txt (it includes
     nothing from the game), plus `Tests/Game/Test_Materials.cpp`. Tests:
     - heat ↔ temperature round trips in each phase
     - the plateaus return the melting and boiling points
     - `phaseAfterHeatChange` finishes changes only at the band edges, both ways
     - `meltedShare` covers 0 to 1
     - every spawn temperature lies inside its phase (`phaseAfterHeatChange` keeps the phase it spawned in)
     - `packMatter` gives a different byte, under 256, for every material and phase
   - **Gate:** identity gate, plus the new tests pass.
2. **Rendering** (4.1, 4.2).
   - **Gate:** identity gate. Marco looks: default debris is rock-gray; the temperature view shows 250 K spawns in
     cyan-blue.
3. **Spawn UI** (3.3, 3.4).
   - **Gate:** tests pass (including the upward dropdown test). Every material in every state shows its color, and
     its temperature in the visor, both in the preview and after spawning. The identity gate holds with the default
     choice.
4. **Fluid forces** (5.3 restitution only, 5.6 without conduction, 5.7). This works without thermodynamics: spawn
   liquid Water, liquid Rock and Hydrogen gas clusters.
   - **Gate:** identity gate (no fluids in default scenes).
   - **Marco judges the look:** a liquid Rock cluster crash, a water blob in space, a hydrogen puff, steam.
   - Tune viscosity, cohesion and pressure here, before heat is added.
5. **Heat** (5.2, 5.3 heat lines, 5.4, 5.5, conduction in 5.6, 5.8).
   - **Gate:** identity gate.
   - Then one run of a new draft harness, `Notes/drafts/Harnesses/thermal_harness.cpp` (built like the others).
     It prints four numbers:
     1. seconds until a thermo liquid Water cluster in space is all ice
     2. seconds until a thermo liquid Rock cluster is all solid
     3. the mean temperature rise of a thermo Rock pile resting in the box under scene A's gravity after 60 s
        (target: under 50 K. If it fails, raise `HEAT_FLOOR_GRAVITY_TICKS` to 4; if it still fails, remove bounce
        heating and keep shatter and accretion heat only)
     4. the hottest fragment and the share of liquid fragments after two thermo Rock planets (radius 80,
        mass 5e7) collide head-on at 3000 px/s
   - Marco looks at the same scenes in the temperature visor.
6. **Promotion** (5.9).
   - **Gate:** identity gate. In game, a thermo liquid Rock cluster cools into one rock body (or a few); a thermo
     liquid Water cluster freezes into ice and promotes. Delete removes the promoted body with its cluster.
7. **Determinism coverage.**
   - Add `heat` and the phase to `universeChecksum` (DeterminismCheck.cpp).
   - Add scene 7: a static planet in the box, plus thermo clusters of liquid Rock, liquid Water and Hydrogen gas,
     plus two thermo Rock planets colliding fast enough to shatter, run for 1200 ticks.
   - `Scripts/Apple/CheckDeterminism.sh update` on Mac, then Marco runs `Scripts\Windows\CheckDeterminism.bat`.
   - **Gate:** Windows MATCH.
8. **Notes.**
   - PHYSICS_REQUIREMENTS.md gets a short "Materials and heat" section pointing here, and the "Phases from
     temperature" idea under To build / try becomes "built".
   - CLAUDE_NOTES gets an entry.
   - The harness README describes thermal_harness.

Steps 1 to 3 change nothing in the physics and can be committed together. After step 4, Marco can judge the liquid
look before any heat exists.

---

## 8. Determinism, threading and performance

- **Determinism:** only plus, minus, times, divide, `sqrt` and `std::clamp`. No new transcendental functions in the
  physics: the shader's log10 is drawing only. Union-find, promotion order and every loop order are fixed.
- **Threading:** only `updateHeatAndPhases` (particles) goes through the WorkerPool. Fluid forces and conduction run
  in the existing sequential pair pass, which stays single-threaded, as it is today.
- **Cost with thermodynamics off and no fluids:** a few byte compares per contact. The identity gate's benchmark
  should stay within noise.
- **Cost with fluids:** about 1.56x candidates from the bigger cells, plus the fluid math per fluid pair. Expect the
  pair pass at roughly 1.5 to 2x in liquid scenes. Read it in F5 ("Coll: debris pairs") rather than with a new
  benchmark.
- **Memory:** GravitationalBody stays 144 bytes (static_assert). Promotion's union-find vectors are members, reused
  between runs.

---

## 9. Out of scope (later)

- Blackbody glow and lighting. A star or planet as a heat source (the environment is 3 K everywhere).
- Plasma, a fourth phase for stars (Phase = 3: the matter byte already has the slot).
- A real incompressible liquid solver (PBF). If deep liquid pools still boil visibly after step 4, that's the next
  plan.
- Rigid shards with shape and rotation (promotion makes discs).
- Per-material solid restitution and friction. Today's inconsistency where a static contact uses
  `ELASTIC_RESTITUTION` as the true restitution and the dynamic one doesn't is left as is.
- Conduction between particles and planets. Gas cooling as it expands. Viscous heating. Density change on melting
  or freezing (the radius and mass never change). Debris-on-debris gravity (gas clouds collapsing into stars).
  Ship damage from hot debris.

## 10. Risks

- **Liquid pools may still jitter under strong gravity:** viscosity damps the boil but the position push still adds
  energy. Judge at step 4; the fallback is PBF (out of scope).
- **Bounce heating in deep piles:** gate 5 measures it; there's a fallback chain.
- **Promotion is capped at 25 macro bodies,** and every macro body costs a pass over all debris (gravity and
  collisions). Big groups only (`PROMOTION_MIN_PARTICLES`).
- **Gas pressure at rock-vapor temperatures (3000 K and up) is explosive** with the starting value. Tune
  `GAS_PRESSURE_PER_KELVIN` at step 4.
- **Condensing gas pops:** gas particles have no hard contacts with each other, so gravity can squeeze them into
  overlap; when they condense, the liquid contacts push the overlap apart at once. If that pop shows, a condensing
  particle keeps gas-gas rules with its neighbors until they no longer overlap.
