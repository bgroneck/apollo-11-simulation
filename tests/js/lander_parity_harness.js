// Parity harness for interactive/lander_game.html.
// tests/test_lander_game_parity.py concatenates the HTML's GAME DATA and
// SHARED PHYSICS blocks with this file and runs it under Node. Input (stdin,
// JSON): {cases: [...]}; output (stdout, JSON): one result per case.
// No terrain: touchdown is on the smooth sphere, as in descent/sim.py.

const fs = require("fs");
const input = JSON.parse(fs.readFileSync(0, "utf8"));
const veh = GAME_DATA.vehicle;
const grav = makeSphericalMoon(GAME_DATA.gravity.mu_m3ps2, GAME_DATA.gravity.radius_m, GAME_DATA.gravity.omega_L_radps);
const dt = GAME_DATA.timing.integration_step_s, period = GAME_DATA.timing.guidance_period_s;
const altitude = r => grav.altitude(r);

function runCase(c) {
  if (c.kind === "autopilot") {
    const g = makeApproachGuidance(GAME_DATA.guidance, veh, grav, c.ttg_guess_s, "approach");
    const phases = [], ttg = [];
    const run = simulateClosedLoop((t, x) => { const T = g.command(t, x); phases.push(g.last.phase); ttg.push(g.last.T); return T; },
      c.x0, veh, grav, dt, period, c.t_max_s, altitude);
    return Object.assign(run, { phases: phases, ttg: ttg });
  }
  if (c.kind === "open_loop") {
    // Scripted (throttle, tilt) per guidance update, through the game's attitude mapping.
    let i = 0;
    return simulateClosedLoop((t, x) => {
      const [thr, tilt] = c.schedule[Math.min(i++, c.schedule.length - 1)];
      return thrustFromAttitude(grav, [x[0], x[1], x[2]], thr, tilt, veh.max_thrust_N);
    }, c.x0, veh, grav, dt, period, c.t_max_s, altitude);
  }
  if (c.kind === "commands") {
    // One guidance call per state, each from a fresh guidance with the given guess.
    return {
      out: c.states.map((x, j) => {
        const g = makeApproachGuidance(GAME_DATA.guidance, veh, grav, c.guesses[j], "approach");
        try { const T = g.command(0, x); return { thrust: T, T: g.last.T, phase: g.last.phase, method: g.last.method, throttle: g.last.throttle }; }
        catch (e) { return { error: String(e.message) }; }
      }),
    };
  }
  throw new Error("unknown case " + c.kind);
}

process.stdout.write(JSON.stringify(input.cases.map(runCase)));
