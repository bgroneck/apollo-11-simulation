"""Mission phase implementations.

Ownership (docs/MISSION_CONTRACT.md): each phase thread adds its own modules
here (2A: launch, TLI, coasts, LOI; 2B: surface, LM ascent, rendezvous, TEI;
2C: entry) so the threads do not edit the same files. coast_phase.py is the
generic coast used by the framework tests and available to every phase.
"""
