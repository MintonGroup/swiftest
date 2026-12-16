! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 
!
! The Kepler solvers in this file are adapted from REBOUND (https://github.com/hannorein/rebound, GPL-3.0), by Hanno Rein
! and collaborators (Rein & Liu 2012, A&A 537, A128). We thank the REBOUND project for making them freely available:
!  * swiftest_drift_kepler_vec (with swiftest_drift_kepler_group.inc) follows the vectorized Kepler solver of
!    REBOUND's WHFast512 integrator: Javaheri, Rein & Tamayo (2023, arXiv:2307.05683) and Dagli & Rein (2026,
!    AJ 172, 319, doi:10.3847/1538-3881/aeaa51).
!  * swiftest_drift_one, stumpff_cs3 and stiefel_gs3 are ported from REBOUND's WHFast integrator, integrator_whfast.c
!    (Rein & Tamayo 2015, MNRAS 452, 376, doi:10.1093/mnras/stv1257).
submodule (swiftest) s_swiftest_drift
   use, intrinsic :: ieee_arithmetic, only: ieee_is_normal, ieee_is_nan, ieee_is_finite
   !> 1/n! for n = 0..21 (Stumpff series)
   real(DP), dimension(0:21), parameter :: INVFACT = [ &
      1.0_DP, 1.0_DP, 1.0_DP / 2.0_DP, 1.0_DP / 6.0_DP, 1.0_DP / 24.0_DP, 1.0_DP / 120.0_DP, 1.0_DP / 720.0_DP, &
      1.0_DP / 5040.0_DP, 1.0_DP / 40320.0_DP, 1.0_DP / 362880.0_DP, 1.0_DP / 3628800.0_DP, 1.0_DP / 39916800.0_DP, &
      1.0_DP / 479001600.0_DP, 1.0_DP / 6227020800.0_DP, 1.0_DP / 87178291200.0_DP, 1.0_DP / 1307674368000.0_DP, &
      1.0_DP / 20922789888000.0_DP, 1.0_DP / 355687428096000.0_DP, 1.0_DP / 6402373705728000.0_DP, &
      1.0_DP / 121645100408832000.0_DP, 1.0_DP / 2432902008176640000.0_DP, 1.0_DP / 51090942171709440000.0_DP]

contains

   module subroutine swiftest_drift_body(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! Drift the bodies along their two-body orbits about the central body (heliocentric positions and velocities).
      !!
      !! Adapted from Hal Levison's Swift routine drift_tp.f 
      !! Adapted from David E. Kaufmann's Swifter routine whm_drift_tp.f90
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: self   
         !! Swiftest test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: dt     
         !! Stepsize

      call swiftest_drift_body_kepler(self, nbody_system, param, dt, ldemocratic=.false.)

      return
   end subroutine swiftest_drift_body


   module subroutine swiftest_drift_body_kepler(self, nbody_system, param, dt, ldemocratic)
      !! author: David A. Minton
      !!
      !! Drift the masked bodies along their two-body orbits about the central body, and discard the ones whose drift failed.
      !! In heliocentric coordinates the bodies drift with rh and vh about their own mu; in democratic heliocentric
      !! coordinates (helio, SyMBA) with rh and vb about the central body's G*mass.
      !!
      !! Adapted from David E. Kaufmann's Swifter routines whm_drift_tp.f90 and helio_drift.f90
      !! Adapted from Hal Levison's Swift routines drift_tp.f and drift.f
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: self
         !! Swiftest body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      logical,                      intent(in)    :: ldemocratic
         !! Drift in democratic heliocentric coordinates (rh, vb about the central body's G*mass) instead of
         !! heliocentric ones (rh, vh about each body's mu)
      ! Internals
      integer(I4B), dimension(:), allocatable :: iflag
         !! Vectorized error code flag
      real(DP),     dimension(:), allocatable :: mu
         !! G*mass of the central body, for each body (democratic heliocentric coordinates)

      if (self%nbody == 0) return

      associate(n => self%nbody)
         allocate(iflag(n))
         iflag(:) = 0
         if (ldemocratic) then
            allocate(mu(n))
            mu(:) = nbody_system%cb%Gmass
            call swiftest_drift_all(mu, self%rh, self%vb, n, param, dt, self%lmask, iflag)
         else
            call swiftest_drift_all(self%mu, self%rh, self%vh, n, param, dt, self%lmask, iflag)
         end if
         if (any(iflag(1:n) /= 0)) call swiftest_drift_discard_errors(self, nbody_system, iflag)
      end associate

      return
   end subroutine swiftest_drift_body_kepler


   module subroutine swiftest_drift_discard_errors(self, nbody_system, iflag)
      !! author: David A. Minton
      !!
      !! Discard the bodies whose Kepler drift failed (iflag /= 0): they are flagged for removal at the next discard
      !! check, masked out of the rest of the step, and their status, time and state are recorded. A failed drift can
      !! leave a body partially advanced, so it must not stay in the integration.
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: self
         !! Swiftest body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      integer(I4B), dimension(:),   intent(in)    :: iflag
         !! Kepler solver error flag of each body (nonzero = failed)
      ! Internals
      integer(I4B) :: i
      character(len=STRMAX) :: idstr, timestr, message

      do i = 1, self%nbody
         if (iflag(i) == 0) cycle
         self%status(i) = DISCARDED_DRIFTERR
         self%ldiscard(i) = .true.
         self%lmask(i) = .false.
         if (allocated(self%lcollision)) self%lcollision(i) = .false.
         call self%info(i)%set_value(status="DISCARDED_DRIFTERR", discard_time=nbody_system%t, &
                                     discard_rh=self%rh(:, i), discard_vh=self%vh(:, i))
         write(idstr, *) self%id(i)
         write(timestr, *) nbody_system%t
         write(message, *) trim(adjustl(self%info(i)%name)) // " (" // trim(adjustl(idstr)) // ")" // &
                           " lost due to an error in the Kepler drift at t = " // trim(adjustl(timestr))
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
      end do

      return
   end subroutine swiftest_drift_discard_errors


   module subroutine swiftest_drift_report_lost(id, mu, dt, r, v, lstdout)
      !! author: David A. Minton
      !!
      !! Report a massive body whose Kepler drift failed, before the integrator stops the run. The report goes to the
      !! collision log, or to standard output.
      implicit none
      ! Arguments
      integer(I4B),              intent(in) :: id
         !! Id of the body that failed to drift
      real(DP),                  intent(in) :: mu
         !! G*mass the body was drifted about
      real(DP),                  intent(in) :: dt
         !! Step of the failed drift
      real(DP), dimension(NDIM), intent(in) :: r
         !! Position of the body
      real(DP), dimension(NDIM), intent(in) :: v
         !! Velocity of the body
      logical,                   intent(in) :: lstdout
         !! Write the report to standard output instead of the collision log
      ! Internals
      character(len=STRMAX) :: message

      if (lstdout) then
         write(*,*) " Planet ", id, " is lost!!!!!!!!!!"
         write(*,*) mu, dt
         write(*,*) r(:)
         write(*,*) v(:)
         write(*,*) " STOPPING "
      else
         write(message, *) " Planet ", id, " is lost!!!!!!!!!!", new_line('a'), &
                           mu, dt, new_line('a'), &
                           r(:), new_line('a'), &
                           v(:), new_line('a'), &
                           " STOPPING "
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
      end if

      return
   end subroutine swiftest_drift_report_lost


   module subroutine swiftest_drift_all(mu, x, v, n, param, dt, lmask, iflag)
      !! author: David A. Minton
      !!
      !! Drift the masked bodies along their two-body orbits. The bodies are gathered in chunks into separate component
      !! arrays for the vectorized Kepler solver, then scattered back. With GR on, each body's step is scaled by its
      !! orbital energy.
      !!
      !! Adapted from Hal Levison's Swift routine drift_tp.f 
      !! Adapted from David E. Kaufmann's Swifter routine whm_drift_tp.f9
      implicit none
      ! Arguments
      real(DP), dimension(:),     intent(in)    :: mu    
         !! Vector of gravitational constants
      real(DP), dimension(:,:),   intent(inout) :: x, v  
         !! Position and velocity vectors
      integer(I4B),               intent(in)    :: n     
         !! number of bodies
      class(swiftest_parameters), intent(in)    :: param 
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: dt    
         !! Stepsize
      logical, dimension(:),      intent(in)    :: lmask 
         !! Logical mask of size self%nbody that determines which bodies to drift.
      integer(I4B), dimension(:), intent(out)   :: iflag 
         !! Vector of error flags. 0 means no problem
      ! Internals
      integer(I4B), parameter :: NCHUNK = 256
      real(DP), dimension(NCHUNK) :: cmu, crx, cry, crz, cvx, cvy, cvz, cdt
      integer(I4B), dimension(NCHUNK) :: cidx, cflag
      integer(I4B) :: i, m, k
      real(DP) :: energy, vmag2, rmag

      if (n == 0) return

      m = 0
      do i = 1, n + 1
         if (i <= n) then
            if (.not. lmask(i)) cycle
            m = m + 1
            cidx(m) = i
            cmu(m) = mu(i)
            crx(m) = x(1, i); cry(m) = x(2, i); crz(m) = x(3, i)
            cvx(m) = v(1, i); cvy(m) = v(2, i); cvz(m) = v(3, i)
            if (param%lgr) then
               rmag = norm2(x(:, i))
               vmag2 = dot_product(v(:, i), v(:, i))
               energy = 0.5_DP * vmag2 - mu(i) / rmag
               cdt(m) = dt * (1.0_DP + 3 * param%inv_c2 * energy)
            else
               cdt(m) = dt
            end if
            if (m < NCHUNK) cycle
         end if
         if (m == 0) cycle
         call swiftest_drift_kepler_vec(m, cmu, crx, cry, crz, cvx, cvy, cvz, cdt, cflag)
         do k = 1, m
            x(1, cidx(k)) = crx(k); x(2, cidx(k)) = cry(k); x(3, cidx(k)) = crz(k)
            v(1, cidx(k)) = cvx(k); v(2, cidx(k)) = cvy(k); v(3, cidx(k)) = cvz(k)
            iflag(cidx(k)) = cflag(k)
         end do
         m = 0
      end do

      return
   end subroutine swiftest_drift_all


   module subroutine swiftest_drift_kepler_vec(n, mu, rx, ry, rz, vx, vy, vz, dt, iflag)
      !! author: David A. Minton
      !!
      !! Kepler drift of many bodies at once, arranged so the compiler can use SIMD instructions: bodies are taken in
      !! groups of lanes and every loop runs over all lanes of a group with no branches. The algorithm is that of the
      !! Kepler solver of WHFast512 in REBOUND (https://github.com/hannorein/rebound; Javaheri, Rein & Tamayo 2023;
      !! Dagli & Rein 2026), adapted to Fortran and to compiler auto-vectorization. Groups have a fixed lane count: NWIDE while that many bodies remain,
      !! then NMID, then NNARROW. The compiler turns each loop into straight vector code, and few lanes are wasted, so
      !! small systems stay as fast as large ones. The group solver is written once, in swiftest_drift_kepler_group.inc, and included in one
      !! routine per lane count. Spare lanes of the last group carry a copy of its first body and are discarded. Each
      !! lane's arithmetic involves only its own body, so a body's result does not depend on the group it is in.
      !!
      !! From WHFast's second-order guess, the universal anomaly X takes two Halley steps and one Newton step, with the
      !! Stumpff functions summed as series to 1/21! without argument reduction. A lane whose Newton correction is not
      !! negligible, or whose |beta X**2| is beyond the range where the series is exact, is redone with the scalar WHFast
      !! solver, swiftest_drift_one. The update uses the f - 1, g, fdot, gdot - 1 increments, as WHFast does.
      implicit none
      ! Arguments
      integer(I4B),               intent(in)    :: n !! Number of bodies
      real(DP),     dimension(:), contiguous, intent(in)    :: mu !! G*(central mass + body mass) of each orbit
      real(DP),     dimension(:), contiguous, intent(inout) :: rx, ry, rz, vx, vy, vz
         !! Position and velocity components (updated in place)
      real(DP),     dimension(:), contiguous, intent(in)    :: dt !! Time to drift each body
      integer(I4B), dimension(:), contiguous, intent(out)   :: iflag !! Error flag of each body: nonzero where the solve failed
      ! Internals
      integer(I4B), parameter :: NWIDE = 64, NMID = 8, NNARROW = 4 !! Lane counts of the groups, widest first
      integer(I4B), parameter :: NHALLEY = 2
      real(DP), parameter :: ZMAX = 2.5_DP     !! |beta X**2| beyond which the series to 1/21! loses precision
      real(DP), parameter :: DXTOL = 1.0e-8_DP !! relative size of the Newton correction for a converged lane
      integer(I4B) :: i0

      i0 = 1
      do while (n - i0 + 1 >= NWIDE)
         call solve_wide(i0, NWIDE)
         i0 = i0 + NWIDE
      end do
      do while (n - i0 + 1 >= NMID)
         call solve_mid(i0, NMID)
         i0 = i0 + NMID
      end do
      do while (i0 <= n)
         call solve_narrow(i0, min(NNARROW, n - i0 + 1))
         i0 = i0 + NNARROW
      end do

      return

      contains

         subroutine solve_wide(i0, m)
            !! author: David A. Minton
            !!
            !! Solve Kepler's equation for a group of NWIDE lanes
            implicit none
            integer(I4B), parameter :: NL = NWIDE
            include "swiftest_drift_kepler_group.inc"
         end subroutine solve_wide

         subroutine solve_mid(i0, m)
            !! author: David A. Minton
            !!
            !! Solve Kepler's equation for a group of NMID lanes
            implicit none
            integer(I4B), parameter :: NL = NMID
            include "swiftest_drift_kepler_group.inc"
         end subroutine solve_mid

         subroutine solve_narrow(i0, m)
            !! author: David A. Minton
            !!
            !! Solve Kepler's equation for a group of NNARROW lanes
            implicit none
            integer(I4B), parameter :: NL = NNARROW
            include "swiftest_drift_kepler_group.inc"
         end subroutine solve_narrow
   end subroutine swiftest_drift_kepler_vec


   pure elemental module subroutine swiftest_drift_one(mu, rx, ry, rz, vx, vy, vz, dt, iflag)
      !! author: David A. Minton
      !!
      !! Kepler drift of one body by dt (either sign) with the solver of WHFast (Rein & Tamayo 2015, MNRAS 452, 376),
      !! ported from reb_integrator_whfast_kepler_solver in REBOUND (integrator_whfast.c, GPL-3.0). Solves for the
      !! universal anomaly X with Newton's method from a second-order guess, switching to the Laguerre-Conway (quartic)
      !! method when the first Newton step is large and to bisection if neither converges; iterations stop when X
      !! repeats exactly. The state is updated with the increments f - 1, g, fdot, gdot - 1 so that no roundoff bias is
      !! introduced by adding a large and a small number. Unlike REBOUND, an elliptic step longer than a period is first
      !! reduced modulo the period, which keeps X, and so the precision of the Stumpff functions, bounded.
      !!
      !! This is the scalar solver behind swiftest_drift_kepler_vec, used for single bodies and for the bodies the vector
      !! kernel does not settle.
      implicit none
      ! Arguments
      real(DP),     intent(in)    :: mu !! G*(central mass + body mass)
      real(DP),     intent(inout) :: rx, ry, rz, vx, vy, vz !! Position and velocity components (updated in place)
      real(DP),     intent(in)    :: dt !! Time to drift (either sign)
      integer(I4B), intent(out)   :: iflag !! Error flag: nonzero if the new state is not finite
      ! Internals
      integer(I4B), parameter :: NMAX_QUART = 64, NMAX_NEWT = 32, NMAX_BISECT = 200
      real(DP) :: x0, y0, z0, u0, w0, s0
      real(DP) :: r0, r0i, v2, beta, eta0, zeta0, sqrt_beta, invperiod, x_per_period, dtr0i
      real(DP) :: xx, oldx, oldx2, xg, ri, e, f, fp, fpp, denom, xmin, xmax, h2, q, vq, tmp
      real(DP) :: g0, g1, g2, g3, fh, gh, fdh, gdh, h, period ! h: the step, reduced modulo the period
      real(DP), dimension(NMAX_QUART) :: prevx
      logical :: lconverged, lelliptic
      integer(I4B) :: n, i

      iflag = 0
      if (dt == 0.0_DP) return
      h = dt
      x0 = rx; y0 = ry; z0 = rz
      u0 = vx; w0 = vy; s0 = vz

      r0 = sqrt(x0 * x0 + y0 * y0 + z0 * z0)
      r0i = 1.0_DP / r0
      v2 = u0 * u0 + w0 * w0 + s0 * s0
      beta = 2.0_DP * mu * r0i - v2
      eta0 = x0 * u0 + y0 * w0 + z0 * s0
      zeta0 = mu - beta * r0
      lelliptic = beta > 0.0_DP
      invperiod = 0.0_DP
      x_per_period = 0.0_DP

      if (lelliptic) then
         sqrt_beta = sqrt(beta)
         invperiod = sqrt_beta * beta / (TWOPI * mu)
         x_per_period = TWOPI / sqrt_beta
         ! An elliptic orbit returns to the same state after each period
         if (abs(h) * invperiod > 1.0_DP) then
            period = 1.0_DP / invperiod
            h = h - period * aint(h * invperiod)
         end if
         dtr0i = h * r0i
         xx = dtr0i * (1.0_DP - dtr0i * eta0 * 0.5_DP * r0i) ! second-order guess
      else
         xx = 0.0_DP
      end if

      lconverged = .false.
      oldx = xx

      ! One Newton step
      call stiefel_gs3(beta, xx, g0, g1, g2, g3)
      e = eta0 * g1 + zeta0 * g2
      ri = 1.0_DP / (r0 + e)
      xx = ri * (xx * e - eta0 * g2 - zeta0 * g3 + h)
      xg = oldx ! the X the G functions were last evaluated at

      if (lelliptic .and. abs(xx - oldx) > 0.01_DP * x_per_period) then
         ! Laguerre-Conway (quartic) solver from a linear guess
         xx = beta * h / mu
         do n = 1, NMAX_QUART - 1
            call stiefel_gs3(beta, xx, g0, g1, g2, g3)
            xg = xx
            f = r0 * xx + eta0 * g2 + zeta0 * g3 - h
            fp = r0 + eta0 * g1 + zeta0 * g2
            fpp = eta0 * g0 + zeta0 * g1
            denom = fp + sqrt(abs(16.0_DP * fp * fp - 20.0_DP * f * fpp))
            xx = (xx * denom - 5.0_DP * f) / denom
            if (.not. ieee_is_normal(xx)) exit
            do i = 1, n - 1
               if (xx == prevx(i)) then
                  lconverged = .true.
                  exit
               end if
            end do
            if (lconverged) exit
            prevx(n) = xx
         end do
      else
         ! Newton's method
         do n = 1, NMAX_NEWT - 1
            oldx2 = oldx
            oldx = xx
            call stiefel_gs3(beta, xx, g0, g1, g2, g3)
            xg = xx
            e = eta0 * g1 + zeta0 * g2
            ri = 1.0_DP / (r0 + e)
            xx = ri * (xx * e - eta0 * g2 - zeta0 * g3 + h)
            if (.not. ieee_is_normal(xx)) exit
            if (xx == oldx .or. xx == oldx2) then
               lconverged = .true.
               exit
            end if
         end do
      end if

      if (.not. lconverged) then
         ! Bisection
         if (lelliptic) then
            xmin = x_per_period * floor(h * invperiod)
            xmax = xmin + x_per_period
         else
            h2 = r0 * r0 * v2 - eta0 * eta0
            q = h2 / mu / (1.0_DP + sqrt(1.0_DP - h2 * beta / (mu * mu)))
            vq = sign(sqrt(h2) / q, h)
            xmin = h / (abs(vq * h) + r0)
            xmax = h / q
            if (h < 0.0_DP) then
               tmp = xmin
               xmin = xmax
               xmax = tmp
            end if
         end if
         xx = 0.5_DP * (xmax + xmin)
         do n = 1, NMAX_BISECT
            call stiefel_gs3(beta, xx, g0, g1, g2, g3)
            xg = xx
            f = r0 * xx + eta0 * g2 + zeta0 * g3 - h
            if (f >= 0.0_DP) then
               xmax = xx
            else
               xmin = xx
            end if
            xx = 0.5_DP * (xmax + xmin)
            if (abs(xmax - xmin) <= abs(xmax + xmin) * 1.0e-15_DP) exit
         end do
      end if

      ! REBOUND uses the G functions of the last iterate; at convergence that is X itself or its neighbor in a 2-cycle.
      ! Evaluate them at the final X so f, g, fdot and gdot are consistent with it.
      if (xg /= xx) call stiefel_gs3(beta, xx, g0, g1, g2, g3)
      ri = 1.0_DP / (r0 + eta0 * g1 + zeta0 * g2)
      if (ieee_is_nan(ri)) then
         ! (Almost) straight line motion in the hyperbolic case
         ri = 0.0_DP
         g1 = 0.0_DP
         g2 = 0.0_DP
         g3 = 0.0_DP
      end if

      fh = -mu * g2 * r0i
      gh = h - mu * g3
      fdh = -mu * g1 * r0i * ri
      gdh = -mu * g2 * ri

      rx = x0 + (fh * x0 + gh * u0)
      ry = y0 + (fh * y0 + gh * w0)
      rz = z0 + (fh * z0 + gh * s0)
      vx = u0 + (fdh * x0 + gdh * u0)
      vy = w0 + (fdh * y0 + gdh * w0)
      vz = s0 + (fdh * z0 + gdh * s0)

      if (.not. (ieee_is_finite(rx) .and. ieee_is_finite(ry) .and. ieee_is_finite(rz) .and. &
                 ieee_is_finite(vx) .and. ieee_is_finite(vy) .and. ieee_is_finite(vz))) iflag = 1

      return
   end subroutine swiftest_drift_one


   pure subroutine stumpff_cs3(z0, c0, c1, c2, c3)
      !! author: David A. Minton
      !!
      !! Stumpff functions c0..c3 of z: Horner series to 1/13! after quartering z until |z| <= 0.1, then the
      !! double-angle formulas back up. As stumpff_cs3 in REBOUND's integrator_whfast.c (Rein & Tamayo 2015, sec. 3.5).
      implicit none
      real(DP), intent(in)  :: z0 !! Argument $z$ of the Stumpff functions
      real(DP), intent(out) :: c0, c1, c2, c3 !! Stumpff functions $c_0(z)$ to $c_3(z)$
      integer(I4B) :: n, k, np
      real(DP) :: z, c_odd, c_even

      z = z0
      n = 0
      do while (abs(z) > 0.1_DP)
         z = 0.25_DP * z
         n = n + 1
      end do
      c_odd = INVFACT(13)
      c_even = INVFACT(12)
      do np = 11, 3, -2
         c_odd = INVFACT(np) - z * c_odd
         c_even = INVFACT(np - 1) - z * c_even
      end do
      c3 = c_odd
      c2 = c_even
      c1 = INVFACT(1) - z * c_odd
      c0 = INVFACT(0) - z * c_even
      do k = 1, n
         c3 = (c2 + c0 * c3) * 0.25_DP
         c2 = c1 * c1 * 0.5_DP
         c1 = c0 * c1
         c0 = 2.0_DP * c0 * c0 - 1.0_DP
      end do
   end subroutine stumpff_cs3


   pure subroutine stiefel_gs3(beta, x, g0, g1, g2, g3)
      !! author: David A. Minton
      !!
      !! Stiefel functions G_n(beta, X) = X**n c_n(beta X**2), n = 0..3
      implicit none
      real(DP), intent(in)  :: beta, x !! $\beta$ and universal anomaly $X$
      real(DP), intent(out) :: g0, g1, g2, g3 !! Stiefel functions $G_0$ to $G_3$
      real(DP) :: x2
      x2 = x * x
      call stumpff_cs3(beta * x2, g0, g1, g2, g3)
      g1 = g1 * x
      g2 = g2 * x2
      g3 = g3 * x2 * x
   end subroutine stiefel_gs3


   module subroutine swiftest_drift_cb_rotphase_update(self, param, t, dt)
      !! author: Kaustub Anand
      !!
      !! Compute the rotation phase of the central body at the end of a step of length dt, before the step is taken, and
      !! record the times of the phases at the step's start and end (see swiftest_drift_cb_rotphase_at)
      !! Units: degrees
      !!
      !! initial 0 is set at the x-axis 
      implicit none
      ! Arguments
      class(swiftest_cb),           intent(inout) :: self   
         !! Swiftest central body data structure
      class(swiftest_parameters),   intent(in)    :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t
         !! Time at the start of the step
      real(DP),                     intent(in)    :: dt     
         !! Stepsize

      ! The phase at the end of the step, for the kicks at its end; the step stores it in rotphase when it is done
      self%rotphase_end = MOD(self%rotphase + (.mag. self%rot(:)) * dt, 360.0_DP) ! phase angle calculated in degrees
      self%rotphase_t = t
      self%rotphase_end_t = t + dt

   end subroutine swiftest_drift_cb_rotphase_update


   module function swiftest_drift_cb_rotphase_at(self, t) result(phase)
      !! author: David A. Minton
      !!
      !! Rotation phase of the central body at time t (degrees). The phases at the start and end of the step being taken
      !! (or of the substep an integrator has set up) are kept with their times, and are returned for exactly those times,
      !! so every force evaluated at an end of the step sees the same phase. At any other time the phase advances from
      !! that at the start at the current spin rate.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: self
         !! Swiftest central body data structure
      real(DP),           intent(in) :: t
         !! Time
      ! Result
      real(DP)                       :: phase
         !! Rotation phase (degrees)

      if (t == self%rotphase_t) then
         phase = self%rotphase
      else if (t == self%rotphase_end_t) then
         phase = self%rotphase_end
      else
         phase = mod(self%rotphase + (.mag. self%rot(:)) * (t - self%rotphase_t), 360.0_DP)
      end if
      phase = phase + self%phase_twist()

      return
   end function swiftest_drift_cb_rotphase_at


   module function swiftest_drift_cb_phase_twist(self) result(twist)
      !! author: David A. Minton
      !!
      !! Change in the rotation phase as the spin axis moves from rotaxis to that of rot. The rotation phase is measured
      !! from the node of the equator (swiftest_drift_equator_node), which is not carried along with the body when the
      !! axis moves: near the pole of the reference plane it swings round quickly. The body is instead turned with the
      !! axis by the shortest rotation that takes one axis to the other, which is how a body spinning about its axis is
      !! turned by a torque across the axis, without work against its field. The meridian of phase zero, the node of
      !! rotaxis, is turned so, and the twist is its phase about the new node. It is zero if the axis has not moved.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: self
         !! Swiftest central body data structure
      ! Result
      real(DP)                       :: twist
         !! Change in the rotation phase (degrees)
      ! Internals
      real(DP), dimension(NDIM) :: s, w, n0, nt, n
      real(DP) :: smag, c

      twist = 0.0_DP
      smag = .mag. self%rot(:)
      if (.not. (smag > 0.0_DP)) return
      if (all(self%rotaxis(:) == 0.0_DP)) return
      s(:) = self%rot(:) / smag
      if (all(s(:) == self%rotaxis(:))) return
      c = dot_product(self%rotaxis(:), s(:))
      ! An axis that has turned right over has no shortest rotation; it is not met in a step
      if (.not. (1.0_DP + c > 0.0_DP)) return
      w(:) = self%rotaxis(:) .cross. s(:)
      n0(:) = swiftest_drift_equator_node(self%rotaxis)
      ! Rodrigues' formula for the rotation that takes rotaxis to s
      nt(:) = c * n0(:) + (w(:) .cross. n0(:)) + (dot_product(w(:), n0(:)) / (1.0_DP + c)) * w(:)
      n(:) = swiftest_drift_equator_node(s)
      twist = atan2(dot_product(nt(:), s(:) .cross. n(:)), dot_product(nt(:), n(:))) * RAD2DEG

      return
   end function swiftest_drift_cb_phase_twist


   module subroutine swiftest_drift_cb_rotphase_commit(self)
      !! author: David A. Minton
      !!
      !! Measures the rotation phase from the node of the current spin axis, which becomes rotaxis: the twist since the
      !! axis was last committed (swiftest_drift_cb_phase_twist) is added to the phase. Nothing changes if the axis has
      !! not moved.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(inout) :: self
         !! Swiftest central body data structure
      ! Internals
      real(DP) :: smag
      real(DP), dimension(NDIM) :: s

      smag = .mag. self%rot(:)
      if (.not. (smag > 0.0_DP)) return
      s(:) = self%rot(:) / smag
      if (all(s(:) == self%rotaxis(:))) return
      self%rotphase = modulo(self%rotphase + self%phase_twist(), 360.0_DP)
      self%rotaxis(:) = s(:)

      return
   end subroutine swiftest_drift_cb_rotphase_commit


   pure module function swiftest_drift_equator_node(s) result(n)
      !! author: David A. Minton
      !!
      !! Unit vector along the node of the equator of spin axis s on the reference plane, z x s, from which the rotation
      !! phase is measured, as the IAU measures the prime meridian angle W; the x axis if s is along z.
      implicit none
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: s
         !! Spin axis (unit vector)
      ! Result
      real(DP), dimension(NDIM)             :: n
         !! Unit vector along the node
      ! Internals
      real(DP) :: nmag

      n(:) = [-s(2), s(1), 0.0_DP] ! z x s
      nmag = norm2(n)
      if (nmag > 10 * epsilon(1.0_DP)) then
         n(:) = n(:) / nmag
      else
         n(:) = [1.0_DP, 0.0_DP, 0.0_DP]
      end if

      return
   end function swiftest_drift_equator_node


end submodule s_swiftest_drift
