"""Apollo command module entry guidance, reconstructed from the Apollo 11 flight software.

Source: the Apollo 11 CM computer program Colossus 2A (Comanche 055, assembled
1 April 1969), file REENTRY_CONTROL.agc, AGC listing pages 844-882, and its
variable list ENTRY_LEXICON.agc (pages 837-843), as transcribed by the Virtual
AGC project (source id COMANCHE055 in docs/SOURCES.md). The logic and every
constant below are taken from that listing; the AGC's fixed-point scalings
were removed by hand and the constants converted to SI. Each equation's
listing label is given in the comments and the derivation is in
docs/derivation_2C_entry.md. This is a reconstruction for a 3-DOF simulation,
not a bit-exact emulation: see "Differences from the flight program" in that
document.

The guidance is called every 2 s (the AGC's entry cycle) with the vehicle's
navigated state and the sensed aerodynamic acceleration, and returns a bank
angle command. Phases (AGC major modes and labels):

    P63  INITROLL before 0.05 g: hold lift up (HEADSUP = lift up).
    P64  INITROLL after 0.05 g: lift up (or down for a shallow entry) until the
         drag exceeds KA, then CONSTD (constant drag) until rdot > -700 ft/s;
         then HUNTEST: predict the range of a skip ("up-control") trajectory
         and adjust its reference L/D (LEWD) until the predicted range
         matches the range to the target.
    P65  UPCONTRL: track the analytic up-control reference (VREF, RDOTREF).
    P66  KEP2: ballistic (Kepler) arc above the atmosphere when drag < Q7.
    P67  PREDICT3: final phase, linear perturbation about a stored reference
         trajectory (13-point table) with range sensitivities; roll commands
         stop below 1000 ft/s.
    Throughout: lateral logic (roll reversals inside a crossrange corridor
    that narrows with V^2) and, in the final phase, a g limiter.

Bank sign convention: this module's bank angle is positive when the lift
vector is rolled to the right of the velocity (mission/aero.py). The AGC's
ROLLC has the opposite sign (its K2ROLL = -sign(LATANG) with LATANG > 0 for a
target to the right); only the sign convention differs.

Units: SI inside (m, m/s, m/s^2, rad, s). Ranges are central angles (rad);
the AGC expressed them in nautical miles of 1 arc-minute each (21,600 n mi =
2 pi), which is used to convert its constants.
"""

from dataclasses import dataclass, field

import numpy as np

from mission.constants import FT

NM = 2.0 * np.pi / 21600.0          # rad per AGC nautical mile (one arc-minute)

# ---------------------------------------------------------------- constants (REENTRY_CONTROL.agc p. 879-881)
VSAT = 25766.1973 * FT              # "VS = VSAT = 25766.1973 FT/SEC"
RE = 21202900.0 * FT                # "RE = 21,202,900 FEET"
HS = 28500.0 * FT                   # atmosphere scale height used throughout (2HS, -HSCALED, C12)
G_AGC = 32.2 * FT                   # one g in the AGC's scalings (805 = 25 g, 128.8 = 4 g)
C1 = 1.25                           # 2C1HS
Q3 = 0.07 * NM / FT                 # Q3: final-phase range per unit VL, 0.07 n mi per ft/s
Q5 = 0.3 * 23500.0 * NM             # Q5: gamma-correction range, 7050 n mi per rad
Q6 = 0.0349                         # Q6: "2 DEG.", rad
Q7F = 6.0 * FT                      # Q7F: minimum drag for up-control, 6 ft/s^2
KDMIN = 0.5 * FT                    # Q7FKDMIN = Q7F + KDMIN = 6.5 ft/s^2
Q19 = 0.5                           # Q19: GAMMAL1 smoothing
VLMIN = 18000.0 * FT                # VLMIN
VMIN = VSAT / 2.0                   # VMIN: switch to Earth-relative velocity in final phase
KB1 = 3.4                           # 1/KB1 = 1/3.4: up-control rdot gain, s
KB2 = 0.0034 / FT                   # -1/KB2: up-control L/D gain, 0.0034 per ft/s
VQUIT = 1000.0 * FT                 # VQUIT: stop steering
C18 = 500.0 * FT                    # C18: VLTEST margin
C20 = 175.0 * FT                    # C20: above this drag no negative L/D, roll over top
C21 = 140.0 * FT                    # C21: above this drag suppress lateral switch in up-control
RANGE_TOL = 25.0 * NM               # 25NM: HUNTEST convergence
C16 = 0.01 / FT                     # K1D: drag error gain, 0.01 per ft/s^2
C17 = 0.001 / FT                    # K2D: rdot error gain, 0.001 per ft/s
D_005G = 0.05 * G_AGC               # .05G
LATBIAS = 4.0 * 0.00003             # LATBIAS, rad (stored scaled by 1/4)
GMAX = 8.0 * G_AGC                  # GMAX/2 = "8 GS / 2"
CHOOK = 0.25                        # CHOOK = .25/16
CH1 = 1.0                           # CH1: "16 CH1/25 = 16 (1) /25"
VRCONT = 700.0 * FT                 # VRCONT: rdot that ends constant drag
K44 = 19749550.0 * FT               # 1/K44 = 2 VS/19749550
VFINAL = 26600.0 * FT               # VFINAL
VFINAL1 = 27000.0 * FT              # VFINAL1: below this skip straight to final phase
KA1, KA2 = 1.3, 0.2 * G_AGC         # KA = KA1 LEQ^3 + KA2 (LEQ in g)
KA3 = 360.0 / 128.8                 # D0 = KA3 LEQ + KA4 ("= 90 4/805")
KA4 = 40.0 * FT
KALIM = 1.5 * G_AGC                 # KALIM
Q7MIN = 40.0 * FT                   # Q7MIN = KA4
TGO_PER_RAD = 1000.0                # KTETA: time to target before final phase, s per rad
LEWD1 = 0.15                        # LEWD1: initial up-control reference L/D
DLEWD0 = -0.05                      # DLEWD0
COS15 = 0.965                       # COS15

# Final-phase reference trajectory (VREFER table, p. 876-878), decoded from the
# AGC scalings: velocity (ft/s), dR/dD (n mi per ft/s^2), dR/drdot (n mi per
# ft/s), reference rdot (ft/s), range to go (n mi), reference drag (ft/s^2),
# dR/d(L/D) (n mi). The last row is the table's "high velocity for safety" point.
_V = np.array([.019288, .040809, .076107, .122156, .165546, .196012, .271945, .309533,
               .356222, .404192, .448067, .456023, .67918]) * 51532.3946
_F1 = np.array([-.010337, -.016550, -.026935, -.042039, -.058974, -.070721, -.098538,
                -.107482, -.147762, -.193289, -.602557, -.99999, -.99999]) * (2700.0 / 805.0)
_F2 = -np.array([-.0478599, -.0683663, -.1343468, -.2759846, -.4731437, -.6472087, -1.171693,
                 -1.466382, -1.905171, -2.547990, -4.151220, -5.813617, -5.813617]) * (2700.0 / 51532.3946)
_RDOT = np.array([-.0134001, -.013947, -.013462, -.011813, -.0095631, -.00806946, -.006828,
                  -.00806946, -.0109791, -.0151498, -.0179817, -.0159061, -.0159061]) * 51532.3946
_RTOGO = np.array([.0008067, .0032963, .0081852, .017148, .027926, .037, .063296, .077889,
                   .098815, .127519, .186963, .238148, .294185185]) * 2700.0
_AREF = -np.array([-.051099, -.074534, -.101242, -.116646, -.122360, -.127081, -.147453,
                   -.155528, -.149565, -.118509, -.034907, -.007950, -.007950]) * 805.0
_F3 = np.array([.004491, .008081, .016030, .035815, .069422, .104519, .122, .172407, .252852,
                .363148, .512963, .558519, .558519]) * 2700.0

FINAL_PHASE_TABLE = {
    "v_mps": _V * FT,
    "dr_dd_rad_per_mps2": _F1 * NM / FT,
    "dr_drdot_rad_per_mps": _F2 * NM / FT,
    "rdot_ref_mps": _RDOT * FT,
    "range_to_go_rad": _RTOGO * NM,
    "drag_ref_mps2": _AREF * FT,
    "dr_dlod_rad": _F3 * NM,
}

PROGRAM = {"INITROLL": 64, "HUNTEST": 64, "UPCONTRL": 65, "KEP2": 66, "PREDICT3": 67, "STEEROFF": 67}


def final_phase_reference(v_mps):
    """Interpolate the final-phase table at speed v_mps (linear, clamped to the table's first segment)."""
    t = FINAL_PHASE_TABLE
    vv = t["v_mps"]
    k = int(np.clip(np.searchsorted(vv, v_mps, side="right") - 1, 0, len(vv) - 2))
    w = (v_mps - vv[k]) / (vv[k + 1] - vv[k])
    return {key: float(col[k] + w * (col[k + 1] - col[k])) for key, col in t.items() if key != "v_mps"}


@dataclass
class EntryNavigation:
    """Inputs to one guidance cycle.

    t_s: GET (s). r (m), v_inertial (m/s), v_relative (m/s): ECI components.
    drag_mps2: sensed aerodynamic acceleration magnitude (m/s^2).
    target_unit: unit vector to the splashdown target in ECI at the predicted
        arrival time (callable tgo_s -> unit vector, so the guidance can rotate
        the target with the Earth by its own time-to-go estimate).
    """

    t_s: float
    r: np.ndarray
    v_inertial: np.ndarray
    v_relative: np.ndarray
    drag_mps2: float
    target_unit: object


@dataclass
class EntryGuidance:
    """State machine of the Colossus 2A entry guidance (one instance per entry).

    lad: LADPAD, the L/D the guidance assumes for the vehicle (lexicon nominal 0.3).
    lod: LODPAD, the final-phase reference L/D (lexicon nominal 0.18).
    headsup: True = lift up before 0.05 g (Apollo 11 flew lift up).
    """

    lad: float = 0.30
    lod: float = 0.18
    headsup: bool = True
    huntest_max_iter: int = 20

    # Internal state (AGC erasables and flags).
    mode: str = "INITROLL"
    ld: float = field(default=None)
    k2roll: float = 0.0
    inrlsw: bool = False
    g05sw: bool = False
    egsw: bool = False
    relvelsw: bool = False
    gonepast: bool = True
    noswitch: bool = False
    roll_over_top: bool = False
    hind: bool = False
    rollc: float = 0.0
    lewd: float = LEWD1
    dlewd: float = DLEWD0
    diffold: float = 0.0
    q7: float = Q7F
    factor: float = 1.0
    kat: float = 0.0
    d0: float = 0.0
    v1 = a0 = a1 = alp = fact1 = fact2 = vl = gammal = gammal1 = vs1 = dvl = dhook = ahookdv = 0.0
    thetah: float = 0.0
    latang: float = 0.0
    predicted_range: float = float("nan")
    log: list = field(default_factory=list)

    def __post_init__(self):
        if self.ld is None:
            self.ld = self.lad if self.headsup else -self.lad   # L/D = -LAD SGN(HEADSUP)
        self.ldcminr = self.lad * COS15                          # L/DCMINR = LAD COS(15)
        self.klat = self.lad / 24.0                              # KLAT = LAD/24
        self.q2 = (-1152.0 + 500.0 * self.lad) * NM               # Q2 = -1152 + 500 LAD (n mi)
        self.huntest_calls = 0
        self.huntest_failures = 0
        self.lateral_switches = 0

    # ------------------------------------------------------------ TARGETNG
    def _targeting(self, nav):
        """Speed, rdot, range angle THETAH and LATANG (TARGETNG, p. 848-850)."""
        vel = nav.v_relative if self.relvelsw else nav.v_inertial
        unitr = nav.r / np.linalg.norm(nav.r)
        self.V = float(np.linalg.norm(vel))
        self.vsq = (self.V / VSAT) ** 2
        self.leq = (self.vsq - 1.0) * G_AGC                     # LEQ = (VSQ - 1) g
        self.rdot = float(vel @ unitr)
        self.D = nav.drag_mps2
        uni = np.cross(vel, unitr)
        uni /= np.linalg.norm(uni)                              # UNI = UNIT(V x R): points right
        # Time to go for the Earth's rotation of the target (GETETA/UPDATERT):
        # 1000 s per rad of range before the final phase, range/V in it, and
        # zero once Earth-relative velocity is in use (RELVELSW set: the
        # target is then taken where it is now).
        if self.relvelsw:
            tgo = 0.0
        elif self.egsw:
            tgo = self.thetah * RE / self.V
        else:
            tgo = self.thetah * TGO_PER_RAD
        rt = nav.target_unit(tgo)
        self.latang = float(rt @ uni)
        self.goneby = float(np.cross(rt, unitr) @ uni) < 0.0
        self.thetah = float(np.arccos(np.clip(rt @ unitr, -1.0, 1.0)))   # THETAH = ARCCOS(RT.UNITR)
        if self.egsw and not self.relvelsw and self.V < VMIN:
            self.relvelsw = True                                # SUBETA: relative velocity from now on
        self.g05sw = self.D >= D_005G

    # ------------------------------------------------------------ main entry point
    def command(self, nav):
        """One 2-s guidance cycle. Returns the bank-angle command (rad, this module's sign)."""
        self._targeting(nav)
        self.roll_over_top = False
        self.noswitch_cycle = False
        handlers = {"INITROLL": self._initroll, "HUNTEST": self._huntest_entry,
                    "UPCONTRL": self._upcontrol, "KEP2": self._kep2,
                    "PREDICT3": self._predict3, "STEEROFF": lambda: None}
        handlers[self.mode]()
        self.log.append({"t_s": nav.t_s, "mode": self.mode, "ld": self.ld, "rollc": self.rollc,
                         "thetah": self.thetah, "latang": self.latang, "lewd": self.lewd,
                         "predicted_range": self.predicted_range})
        return self.rollc

    @property
    def program(self):
        """AGC major mode number (63 before 0.05 g)."""
        if self.mode == "INITROLL" and not self.g05sw and not self.inrlsw:
            return 63
        return PROGRAM[self.mode]

    # ------------------------------------------------------------ INITROLL (p. 853-854)
    def _initroll(self):
        if self.inrlsw:
            if self.rdot + VRCONT < 0.0:                        # INITRL1 -> KATEST
                if self.kat - self.D >= 0.0:
                    return self._limit()
                return self._constd()
            self._forehunt()
            self.mode = "HUNTEST"
            return self._huntest_entry()
        if not self.g05sw:
            return self._limit()                                # hold HEADSUP attitude
        # First pass after 0.05 g.
        leq_g = self.leq / G_AGC
        self.kat = min(KA1 * leq_g**3 * G_AGC + KA2, KALIM)     # KA = KA1 LEQ^3 + KA2, <= KALIM
        self.gonepast = False
        self.inrlsw = True
        if self.V < VFINAL1:                                    # low-speed entry: Kepler/final logic
            self.mode = "KEP2"
            return self._limit()
        self.d0 = KA3 * self.leq + KA4                          # D0 = KA3 LEQ + KA4
        self.ld = self.lad
        if self.V - VFINAL + K44 * (self.rdot / self.V) ** 3 >= 0.0:
            self.ld = -self.lad                                 # shallow entry: start lift down
        return self._limit()

    def _constd(self):
        """Constant-drag controller (CONSTD, p. 867-868)."""
        rdotref = -2.0 * HS * self.d0 / self.V                  # RDOTREF = -2 HS D0 / V
        ld = -self.leq / self.d0 + C16 * (self.D - self.d0) - C17 * (self.rdot - rdotref)
        return self._negtests(ld)

    def _downcontrol(self):
        """Initial part of up-control while V > V1 (DOWNCNTL, p. 867-868)."""
        rdtr = self.lad * (self.v1 - self.V)                    # RDTR = LAD (V1 - V)
        dref = (self.V / self.v1) ** 2 * self.a0 - (self.V - self.v1) ** 2 * self.lad / (2.0 * C1 * HS)
        ld = self.lad + C16 * (self.D - dref) - C17 * (self.rdot - rdtr)
        return self._negtests(ld)

    def _negtests(self, ld):
        """NEGTESTS (p. 866): above C20 drag, no negative lift and roll over the top."""
        self.ld = ld
        if self.D - C20 >= 0.0:
            self.roll_over_top = True                           # CLEAR LATSW
            if self.ld < 0.0:
                self.ld = 0.0
        return self._limit()

    # ------------------------------------------------------------ HUNTEST and RANGER (p. 855-863)
    def _forehunt(self):
        self.diffold = 0.0
        self.dlewd = DLEWD0
        self.lewd = LEWD1
        self.hind = False

    def _huntest_entry(self):
        """Iterate HUNTEST/RANGER on LEWD within the cycle (the AGC's SIDETRAK loop)."""
        self.huntest_calls += 1
        for _ in range(self.huntest_max_iter):
            outcome = self._huntest_pass()
            if outcome != "iterate":
                return
        # Not converged in this cycle: keep the previous roll command (the AGC
        # likewise issued no new command while HUNTEST was side-tracked).
        self.huntest_failures += 1

    def _huntest_pass(self):
        self.a1 = self.D
        tem1b = self.lad if self.rdot < 0.0 else self.lewd
        self.v1 = self.V + self.rdot / tem1b                    # V1 = V + RDOT/TEM1B
        self.a0 = (self.v1 / self.V) ** 2 * (self.D + self.rdot**2 / (2.0 * C1 * HS * tem1b))
        if self.rdot >= 0.0:
            self.a1 = self.a0
        if self.ld < 0.0:
            self.v1 -= VQUIT                                    # "IF L/D NEG, V1 = V1 - 1000"
        self.alp = 2.0 * C1 * HS * self.a0 / (self.lewd * self.v1**2)
        self.fact1 = self.v1 / (1.0 - self.alp)
        self.fact2 = self.alp * (self.alp - 1.0) / self.a0
        self.vl = self.fact1 * (1.0 - np.sqrt(max(self.q7 * self.fact2 + self.alp, 0.0)))
        self.gammal1 = self.lewd * (self.v1 - self.vl) / self.vl
        if self.vl < VLMIN:
            self._prefinal()
            return "done"
        vbars = (self.vl / VSAT) ** 2
        if VSAT - self.vl < 0.0:                                # exit faster than circular: keep CONSTD
            self.mode = "HUNTEST"
            self._constd()
            return "done"
        self.dvl, self.vs1 = VSAT - self.vl, VSAT
        if self.v1 < VSAT:
            self.dvl, self.vs1 = self.v1 - self.vl, self.v1
        self.dhook = self._dhook(self.vs1)
        self.ahookdv = CHOOK * (self.dhook / self.q7 - 1.0)     # AHOOK * DVL
        gammal = self.gammal1 - CH1 * (G_AGC / self.dhook) * (self.dvl / self.vl) ** 2 * (1.0 + self.ahookdv)
        if gammal < 0.0:                                        # NEGAMA: move VL so GAMMAL = 0
            dvl_corr = (gammal * self.vl / 3.0) / (
                self.lewd / 3.0 - (2.0 / 3.0 + self.ahookdv) * CH1 * (G_AGC / self.dhook) * self.dvl / self.vl)
            self.vl += dvl_corr
            self.q7 = self._dhook(self.vl)                      # Q7 = ((1 - VL/FACT1)^2 - ALP)/FACT2
            vbars = (self.vl / VSAT) ** 2
            gammal = 0.0
        self.gammal = gammal
        self.gammal1 = self.gammal1 + Q19 * (gammal - self.gammal1)

        # RANGER: predicted range = Kepler + final + up + gamma correction + pull-out.
        cosg = 1.0 - gammal**2 / 2.0
        e = np.sqrt(1.0 + (vbars - 2.0) * vbars * cosg**2)
        askep = 2.0 * np.arcsin(np.clip(vbars * cosg * gammal / e, -1.0, 1.0))
        asp1 = self.q2 + Q3 * self.vl
        aspup = (HS / RE) * np.log(self.vl**2 * self.a0 / (self.v1**2 * self.q7)) / self.gammal1
        aspdwn = -self.rdot * self.V / (RE * self.a0 * self.lad)
        asp3 = Q5 * (Q6 - gammal)
        asp = askep + asp1 + aspup + asp3 + aspdwn
        self.predicted_range = float(asp)
        self.range_terms = {"askep": askep, "asp1": asp1, "aspup": aspup, "asp3": asp3, "aspdwn": aspdwn}
        diff = asp - self.thetah
        if abs(diff) < RANGE_TOL:
            self.mode = "UPCONTRL"                              # GOTOUPSY -> P65
            self._upcontrol()
            return "done"
        if not self.hind and diff >= 0.0:                       # too long on the first pass: hold CONSTD
            self.diffold = diff
            self.q7 = Q7F
            self.mode = "HUNTEST"
            self._constd()
            return "done"
        # GETDLEWD: secant step on LEWD.
        self.dlewd = self.dlewd * diff / (self.diffold - diff)
        if self.lewd + self.dlewd < 0.0:
            self.dlewd = -self.lewd / 2.0
        self.lewd += self.dlewd
        if self.lewd >= 1.0:                                    # LEWDOVFL
            self.lewd = 1.0 - 2.0**-28
            self.diffold = diff
            self.q7 = Q7F
            self.mode = "HUNTEST"
            self._constd()
            return "done"
        self.hind = True
        self.diffold = diff
        self.q7 = Q7F
        return "iterate"

    def _dhook(self, v):
        """DHOOKYQ7: drag on the up-control reference at speed v."""
        return ((1.0 - v / self.fact1) ** 2 - self.alp) / self.fact2

    # ------------------------------------------------------------ UPCONTRL (p. 864-866)
    def _upcontrol(self):
        if self.D - C21 >= 0.0:
            self.noswitch = True
        if self.V - self.v1 >= 0.0:
            return self._downcontrol()
        if self.D - self.q7 < 0.0:
            self.mode = "KEP2"                                  # KEP -> P66
            return self._kep2()
        if self.rdot < 0.0 and self.V - self.vl - C18 < 0.0:    # VLTEST
            return self._prefinal()
        if self.D - self.a0 >= 0.0:
            self.ld = self.lad
            return self._limit()
        vref = self.fact1 * (1.0 - np.sqrt(max(self.fact2 * self.D + self.alp, 0.0)))
        rdotref = self.lewd * (self.v1 - vref)
        if self.vs1 - vref >= 0.0:                              # hook correction near the exit
            dv = self.vs1 - vref
            rdotref -= CH1 * (1.0 + dv * self.ahookdv / self.dvl) * G_AGC * dv**2 / (self.dhook * vref)
        if self.D - Q7MIN >= 0.0:
            # FACTOR = (D - Q7)/(A1 - Q7) <= 1: the divisor is popped from the
            # push-down list ("DDV" with no operand), lexicon "max value 1".
            self.factor = (self.D - self.q7) / (self.a1 - self.q7)
        dld = -KB2 * self.factor * ((self.rdot - rdotref) * self.factor * KB1 + self.V - vref)
        if abs(dld) > 0.1:                                      # "nonlinear circuit for reducing high gain"
            dld = np.sign(dld) * (0.1 + 0.1 * (abs(dld) - 0.1))
        self.vref, self.rdotref = vref, rdotref
        return self._negtests(self.lewd + dld)

    # ------------------------------------------------------------ KEP2 (p. 869)
    def _kep2(self):
        if Q7F + KDMIN - self.D < 0.0:
            return self._prefinal()
        if not self.g05sw:
            self.rollc = 0.0                                    # below 0.05 g: roll command 0
        # Otherwise the last roll command is held.

    # ------------------------------------------------------------ final phase (p. 870-872)
    def _prefinal(self):
        self.mode = "PREDICT3"
        self.egsw = True
        return self._predict3()

    def _predict3(self):
        if self.V < VQUIT:
            self.mode = "STEEROFF"                              # hold the last roll command
            return
        ref = final_phase_reference(self.V)
        predang = (ref["range_to_go_rad"] + ref["dr_dd_rad_per_mps2"] * (self.D - ref["drag_ref_mps2"])
                   + ref["dr_drdot_rad_per_mps"] * (self.rdot - ref["rdot_ref_mps"]))
        self.predicted_range = float(predang)
        if self.gonepast or self.goneby:
            self.gonepast = True
            self.ld = -self.lad                                 # GONEGLAD: past the target, lift down
        else:
            # L/D = LOD + 4 (THETA - PREDANG) / (dR/d(L/D)), limited to +-LAD.
            self.ld = float(np.clip(self.lod + 4.0 * (self.thetah - predang) / ref["dr_dlod_rad"],
                                    -self.lad, self.lad))
        return self._glimiter()

    def _glimiter(self):
        """GLIMITER (p. 872): lift up if the predicted peak load would exceed GMAX."""
        if GMAX / 2.0 - self.D < 0.0:
            if GMAX - self.D < 0.0:
                self.ld = self.lad
            else:
                xlim = np.sqrt(2.0 * HS * (GMAX - self.D) * (self.leq / GMAX + self.lad)
                               + (2.0 * HS * GMAX / self.V) ** 2)
                if self.rdot + xlim < 0.0:
                    self.ld = self.lad
        return self._limit()

    # ------------------------------------------------------------ lateral logic and roll (p. 873)
    def _limit(self):
        """LIMITL/D: lateral switch logic, then ROLLC = K2ROLL arccos((L/D)/LAD)."""
        ld1 = self.ld
        if self.k2roll == 0.0:
            self.k2roll = 1.0 if self.latang >= 0.0 else -1.0   # bank toward the target first
        if not self.gonepast:
            y = self.klat * self.vsq + LATBIAS                  # Y = KLAT VSQ + LATBIAS (rad)
            switch_test = True
            if abs(self.ld) - self.ldcminr >= 0.0:
                if self.k2roll * self.latang > 0.0:             # already banked toward the target:
                    ld1 = self.ldcminr * np.sign(self.ld)       # keep at least 15 deg of bank (L357)
                    switch_test = False
                else:
                    y = y / 2.0
            if switch_test and -self.k2roll * self.latang - y > 0.0:
                if self.noswitch:
                    self.noswitch = False                       # BONCLR NOSWITCH: skip this switch
                else:
                    self.k2roll = -self.k2roll
                    self.lateral_switches += 1
        self.noswitch = False
        self.rollc = float(self.k2roll * np.arccos(np.clip(ld1 / self.lad, -1.0, 1.0)))
        return self.rollc
