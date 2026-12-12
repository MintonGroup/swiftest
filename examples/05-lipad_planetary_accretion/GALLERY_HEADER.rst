.. _gal-lipad:

Planetary Accretion with LIPAD
==============================

These examples use the LIPAD integrator (``integrator="lipad"``), Swiftest's reimplementation of the Lagrangian
Integrator for Planetary Accretion and Dynamics of Levison, Duncan & Thommes (2012, AJ 144, 119). Bodies below
``gmtiny`` are tracers, each standing for many planetesimals of one size; the planetesimals interact with each other
statistically, through collisions, stirring and gas drag, while embryos and the central body interact with everything
through SyMBA.

Each example repeats a validation test with a known answer: an analytic result, a direct N-body integration with
Swiftest's ``symba`` integrator, or a test from Levison et al. (2012).
