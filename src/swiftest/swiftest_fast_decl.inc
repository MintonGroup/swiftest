      ! The declarations of the small-system fast path that do not depend on the integrator. The fast path of an
      ! integrator (whm_fast_kernel.inc, helio_fast_kernel.inc) is written once for every lane count: it is included in
      ! one subroutine per count, each of which declares the parameter NL, so that each is compiled for its own
      ! fixed-size arrays. It declares its arguments and its own state, then includes, in order, this file, then within
      ! its select type on the bodies swiftest_fast_setup.inc, its load of the bodies and swiftest_fast_load.inc,
      ! swiftest_fast_setup2.inc, and in its loop over the steps swiftest_fast_open.inc, its orbital step and the closing
      ! half-step of the tides, and swiftest_fast_close.inc; after the loop its own write-back and
      ! swiftest_fast_writeback.inc; and after contains swiftest_fast_procs.inc and its own procedures. It declares the
      ! logical parameter LBARY, true if its kicks are to barycentric velocities (the democratic heliocentric
      ! integrators), which sets the frame of the zonal field and the perturbers' accelerations and of their ledger, and
      ! the logical parameter LRAD, true if the bodies of a pair closer than the sum of their radii do not pull each other
      ! (SyMBA), the squared sums being in rlim2, and the logical parameter LFUSE, true if the closing spin half-step of
      ! each step is combined with the opening one of the next, as the normal path combines them (WHM and Helio), and
      ! false if it is taken at the end of the step (SyMBA, whose collisions use the spins), and the logical parameter
      ! LTP, true if it takes test particles along (ntp of them), whose loading, discard tests and write-back are in
      ! swiftest_fast_tp.inc, included after its contains, and their step in its own procedures.
      real(DP), parameter :: MARGIN = 1.0e-10_DP
         !! Relative margin of the conservative discard tests
      ! The state carried from one step to the next: heliocentric positions and velocities and the accelerations of the
      ! last kick
      real(DP), dimension(NL) :: rx, ry, rz, vx, vy, vz, ax, ay, az
      ! The same at the start of the step being taken, to undo it
      real(DP), dimension(NL) :: rx0, ry0, rz0, vx0, vy0, vz0, ax0, ay0, az0
      ! The heliocentric positions at the start of the last step kept, for the arrays of positions at the ends of a step
      real(DP), dimension(NL) :: rbx, rby, rbz
      real(DP), dimension(NL) :: gm, mu, w, cdt, agx, agy, agz
      ! The G m of body m in its pull on body l (none on itself, or on a spare lane), and what keeps the distance of
      ! a body from itself from vanishing
      real(DP), dimension(NL, NL) :: wpair, selfpair, rlim2
      ! The central body's zonal field: the bodies' accelerations, and their values at the start of the step
      real(DP), dimension(NL) :: aox, aoy, aoz, aox0, aoy0, aoz0
      ! The spins (rad / TU), at the start of the step, the figure factor of each body and its polar moment of inertia
      real(DP), dimension(NL) :: sx, sy, sz, sx0, sy0, sz0, shape, inertia
         ! (sx, sy, sz in deg / TU, as pl%rot, converted at each spin step as swiftest_spin_step_system does)
      logical, dimension(NL) :: lprec, lspun
         ! (lprec: the central body precesses the spin; lspun: the spin is carried, for the precession or the tides)
      ! The tides (swiftest_tides_step_system): of the central body (index 0) and each body, the mass, radius, polar
      ! moment of inertia, and response (k2 / Q or k2 tau); whether the body takes part; and the heat they raised
      real(DP), dimension(0:NL) :: tmass, tradius, tip, tresp
      ! For the constant-time-lag tides, taken once rather than in each pair (swiftest_tides_time_lag_pair): of each
      ! body, 1 / mass, its mass squared, its polar moment of inertia and its inverse, and the coefficient 6 G k2 tau R^5
      real(DP), dimension(0:NL) :: tinvm, tm2, tinertia, tinvi, tcoef
      logical, dimension(0:NL) :: lint
      ! The external perturbers (swiftest_ext_pert): whether they act and how many there are; their G m, their positions
      ! relative to the central body and the central body's figure field at them; the part of the accelerations they
      ! give (kept apart for the energy ledger, as swiftest_util_end_ledger_accel_system keeps it); and the energy and
      ! angular momentum of their work, booked once per call, with the ledger entry at the start of the step
      logical :: lext, lbook_ext, lspinstep
      ! rpert holds the perturbers' positions at time trp for the bodies' present positions while lrp is set: the spin
      ! step and the kick that open a step reuse those of the kick that closed the last one
      logical :: lrp
      real(DP) :: trp
      integer(I4B) :: npert, id_ext, kp
      real(DP), dimension(:), allocatable :: gpert
      real(DP), dimension(:,:), allocatable :: rpert, afig, vpert
      logical, dimension(:), allocatable :: lall
      real(DP), dimension(NDIM, NL) :: rr
      real(DP), dimension(NL) :: aex, aey, aez, aex0, aey0, aez0
      real(DP) :: dEext, dEext0, dn
      real(DP) :: rext, rext0
         !! The rate at which the perturbers' field changes the energy at the time of the last accelerations, and its value
         !! at the start of the step (swiftest_ext_pert_potential)
      real(DP), dimension(NDIM) :: dlext, dlext0, dvec, before
      type(swiftest_ledger_entry) :: ledext0
      logical :: ltide, ltide_cb, lconstq, lfresh
      real(DP) :: theat, theat0
      integer(I4B) :: id_tide
      real(DP), dimension(NL) :: peri, atp, peri0, atp0
      integer(I4B), dimension(NL) :: iflag, isperi, isperi0
      real(DP), dimension(NDIM, NL) :: rbeg, rend
      ! The test particles (swiftest_fast_tp.inc), in arrays as long as there are particles: heliocentric positions,
      ! velocities and the accelerations of the last kick, and the same at the start of the step being taken; the
      ! barycentric velocities that the democratic heliocentric integrators carry from one step to the next (LBARY), now
      ! and at the start of the step; of each, the mass term, the GR factor, the step scaled by its orbital energy, the
      ! Kepler solver's flag, the GR acceleration, and the pericenter-passage state
      real(DP), dimension(:), allocatable :: tx, ty, tz, tvx, tvy, tvz, tax, tay, taz
      real(DP), dimension(:), allocatable :: tx0, ty0, tz0, tvx0, tvy0, tvz0, tax0, tay0, taz0
      real(DP), dimension(:), allocatable :: tbx, tby, tbz, tbx0, tby0, tbz0
      real(DP), dimension(:), allocatable :: tmu, tcgr, tcdt, tagx, tagy, tagz, tperi, tatp, tperi0, tatp0
      integer(I4B), dimension(:), allocatable :: tiflag, tisperi, tisperi0
      ! The discard tests of the test particles (swiftest_discard_tp), and the squared radii of the bodies they may hit,
      ! with the margin of the tests
      logical :: ltrmin, ltrmax, ltrmaxu, ltqmin, ltclose
      real(DP), dimension(NL) :: prad2
      integer(I4B) :: i, j, n, ntp
      integer(I8B) :: k, iloop0
      real(DP) :: dt, dth, gmcb, inv_c2, t0, tlast, tstep, tdir
      real(DP) :: r2, vmag2, rmag, energy, s1, s2, s3, u1, u2, u3, a2x, a2y, a2z, f
      real(DP) :: rmin2, rmax2, rmaxu2, qlim, alo, ahi, gmtot, cbx, cby, cbz, cvx, cvy, cvz, bx, by, bz, ux, uy, uz
      logical :: lgr, lcheck, lrmin, lrmax, lrmaxu, lqmin, lfail, lobl, lspin, lvalid
      integer(I4B) :: iperi
      ! The zonal field: its pole, J2 R^2 and J4 R^4, and the central body's reflex (now, at the start of the step being
      ! taken, and at the start of the last step kept)
      real(DP) :: shx, shy, shz, j2rp2, j4rp4
      real(DP), dimension(NDIM) :: aocb, aocb0, dlspin, dlspin0, spin, normal, oldspin
      real(DP) :: pend, pend0, spin_dt, coef, omega
      integer(I4B) :: id_prec
      ! The central body's spin when the bodies' torque on its zonal field turns it (lturn), and the state of the
      ! central body at the start of the step being taken; when neither oblateness, spin precession nor tides need
      ! per-step central-body phase updates, cb%rotphase advances once at batch write-back
      logical :: lturn, lkbeg0, lkend0, lfirst, lrotphase, lsave_cb
      real(DP) :: omega_cb
      real(DP) :: icb, rotphase0, rotphase_end0, rotphase_t0, rotphase_end_t0, tkbeg0, tkend0
      real(DP), dimension(NDIM) :: rot0, dl0, rotaxis0, rotkbeg0, rotkend0, aoblbeg0, aoblend0
      real(DP) :: dlmag0
