"""Full-mission (launch to splashdown) simulation framework.

Phase 1 provides the shared pieces every mission phase uses:

    constants   physical constants with sources
    timescales  mission epoch, GET <-> TT/UTC Julian dates
    ephemeris   Moon and Sun geocentric states (analytic, via ERFA)
    frames      ECI, ECEF, geodetic, MCI, Moon-fixed, landing frame L, LVLH
    forces      Earth (+J2), Moon, Sun gravity; n-body and two-body models
    propagate   fixed-step RK4 with zero-order-hold thrust and stop events
    kepler      conics: elements, Kepler propagation, Lambert, SOI patching
    targeting   finite-difference Newton shooting
    contract    phase interface and hand-off data types
    timeline    historical and simulated event timeline
    datafile    versioned mission data file for the walkthrough
    reference   historical reference values and reference hand-off states

Conventions: docs/CONVENTIONS.md (section "Mission frames").
Hand-off contract: docs/MISSION_CONTRACT.md.
"""
