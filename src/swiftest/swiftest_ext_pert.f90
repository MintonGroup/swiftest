! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(swiftest) s_swiftest_ext_pert
   !! author: David A. Minton
   !!
   !! External perturbers: a one-way nested simulation (issue #186). A small system (a planet and its satellites, say) is
   !! the main simulation, and an ordinary Swiftest simulation of the bodies around it (the Sun and planets, with the
   !! small system as a single body, the host) runs alongside it as a child, taking one step for every K steps of the
   !! main one. The child's bodies exert a tidal acceleration on the small system,
   !!
   !! \[ a_i = \sum_k G M_k \left( \frac{R_k - r_i}{|R_k - r_i|^3} - \frac{R_k}{R_k^3} \right), \]
   !!
   !! where \( r_i \) is the position of body i and \( R_k \) that of perturber k, both relative to the small system's
   !! central body. The positions \( R_k \) between the child's steps are interpolated with a cubic Hermite spline from
   !! the positions and velocities at both ends of the step. The small system does not act on the child.
   !!
   !! When the central body is not spherical, the perturbers also pull on its figure: every body takes the reflex of that
   !! pull (swiftest_ext_pert_acc), and the central body's spin takes its torque (swiftest_ext_pert_spin_cb). The figures of
   !! the orbiting bodies are torqued in swiftest_spin_step_system, and RMVS test particles in close encounters take the
   !! tidal acceleration about the planet they encounter (rmvs_kick_getacch_tp).
   use shgrav
   use swiftest_arrow_store, only: swiftest_arrow_has_frame
   !$ use omp_lib, only: omp_in_parallel
   implicit none

   real(DP), dimension(:,:), allocatable, save :: acc_work
      !! Work space of swiftest_ext_pert_acc, kept between calls, which gfortran would otherwise put on the heap at every
      !! call; it is moved into the call and back, and a call within a parallel region makes its own
   real(DP), dimension(:,:), allocatable, save :: spin_work
      !! The same for the perturbers' positions in swiftest_ext_pert_spin_cb, which calls swiftest_ext_pert_torque_cb
   logical,  dimension(:),   allocatable, save :: mask_work
      !! The same for the mask of ext_pert_figure_acc

   character(*), parameter :: EXT_PERT_TITLE = "external perturbers"
      !! Name of the child simulation at the start of its status blocks on the terminal of the run that drives it

   interface
      function swiftest_c_chdir(path) bind(C, name="swiftest_c_chdir") result(ierr)
         import :: c_char, c_int
         implicit none
         character(kind=c_char), dimension(*), intent(in) :: path
            !! NUL-terminated directory
         integer(c_int)                                   :: ierr
            !! 0 on success
      end function swiftest_c_chdir

      function swiftest_c_getcwd(buf, buflen) bind(C, name="swiftest_c_getcwd") result(ierr)
         import :: c_char, c_int
         implicit none
         character(kind=c_char), dimension(*), intent(out) :: buf
            !! Buffer for the NUL-terminated working directory
         integer(c_int), value,                intent(in)  :: buflen
            !! Length of the buffer
         integer(c_int)                                    :: ierr
            !! 0 on success
      end function swiftest_c_getcwd
   end interface

contains

   pure module function swiftest_ext_pert_tidal(GM, rpert, rbody) result(acc)
      !! author: David A. Minton
      !!
      !! Acceleration of a body at r (rbody) relative to a central body, caused by a perturber at R (rpert), both relative to
      !! the central body: the difference between the perturber's pull on the body and on the central body,
      !!
      !! \[ G M \left( \frac{R - r}{|R - r|^3} - \frac{R}{R^3} \right) = -\frac{G M}{R^3} \left[ r + \frac{f}{1 + f}
      !!    (R - r) \right], \]
      !!
      !! with \( q = r \cdot (r - 2R) / R^2 \), so that \( |R - r|^2 = R^2 (1 + q) \), and \( f = (1 + q)^{3/2} - 1 =
      !! q (3 + 3q + q^2) / (1 + (1 + q)^{3/2}) \), the f(q) of Encke's method (Battin 1987). For a satellite and a distant
      !! perturber \( r \ll R \), and the direct difference of the two terms would lose about \( \log_{10}(R / r) \)
      !! significant digits; this form computes \( f \) without cancellation and keeps full precision.
      implicit none
      ! Arguments
      real(DP),                  intent(in) :: GM
         !! G*mass of the perturber
      real(DP), dimension(NDIM), intent(in) :: rpert
         !! Position of the perturber relative to the central body
      real(DP), dimension(NDIM), intent(in) :: rbody
         !! Position of the body relative to the central body
      ! Result
      real(DP), dimension(NDIM)             :: acc
         !! Acceleration of the body relative to the central body caused by the perturber
      ! Internals
      real(DP) :: R2, q, s, f

      R2 = dot_product(rpert, rpert)
      q = dot_product(rbody, rbody - 2 * rpert) / R2
      s = (1.0_DP + q) * sqrt(1.0_DP + q)
      f = q * (3.0_DP + q * (3.0_DP + q)) / (1.0_DP + s)
      acc(:) = -GM / (R2 * sqrt(R2)) * (rbody(:) + (f / s) * (rpert(:) - rbody(:)))

      return
   end function swiftest_ext_pert_tidal


   pure module subroutine swiftest_ext_pert_position(self, t, rpert)
      !! author: David A. Minton
      !!
      !! Positions of the perturbers relative to the host at time t, interpolated across the child's current step from
      !! \( t_0 \) to \( t_1 = t_0 + \Delta t \). With \( \tau = (t - t_0) / \Delta t \), the cubic Hermite spline is
      !!
      !! \[ R(\tau) = h_{00} R_0 + h_{10} \Delta t V_0 + h_{01} R_1 + h_{11} \Delta t V_1, \]
      !!
      !! with \( h_{00} = 2\tau^3 - 3\tau^2 + 1 \), \( h_{10} = \tau^3 - 2\tau^2 + \tau \), \( h_{01} = -2\tau^3 + 3\tau^2 \)
      !! and \( h_{11} = \tau^3 - \tau^2 \). It matches the positions and velocities at both ends, so the perturbers' paths
      !! are continuous and smooth from one step of the child to the next. With self%llinear the positions are instead
      !! interpolated linearly, which leaves a kink at each end of the step.
      !!
      !! A time on this system's step grid is snapped to the exact fraction \( j / N \) of the child's step, with N steps
      !! of this system per step of the child, so that the end of one step and the start of the next see the same
      !! positions to the last bit whether the time was reached by adding steps or computed afresh on a restart.
      implicit none
      ! Arguments
      type(swiftest_ext_pert),  intent(in)  :: self
         !! External perturbers
      real(DP),                 intent(in)  :: t
         !! Time
      real(DP), dimension(:,:), intent(out) :: rpert
         !! Position of each perturber relative to the host at time t
      ! Internals
      integer(I4B) :: k, j
      real(DP)     :: tau, tau2, tau3, h00, h10, h01, h11, steps

      tau = 0.0_DP
      if (self%dt /= 0.0_DP) then ! dt is negative in a backward run; zero marks a snapshot without an interval
         steps = (t - self%tbeg) / self%dt * self%nsub
         j = nint(steps)
         if (abs(steps - j) < 1e-6_DP) then
            tau = real(j, DP) / self%nsub
         else
            tau = steps / self%nsub
         end if
         tau = min(max(tau, 0.0_DP), 1.0_DP)
      end if
      if (self%llinear) then
         do k = 1, self%npert
            rpert(:, k) = (1.0_DP - tau) * self%rbeg(:, k) + tau * self%rend(:, k)
         end do
      else
         tau2 = tau * tau
         tau3 = tau2 * tau
         h00 = 2 * tau3 - 3 * tau2 + 1.0_DP
         h10 = (tau3 - 2 * tau2 + tau) * self%dt
         h01 = -2 * tau3 + 3 * tau2
         h11 = (tau3 - tau2) * self%dt
         do k = 1, self%npert
            rpert(:, k) = h00 * self%rbeg(:, k) + h10 * self%vbeg(:, k) + h01 * self%rend(:, k) + h11 * self%vend(:, k)
         end do
      end if

      return
   end subroutine swiftest_ext_pert_position


   pure module subroutine swiftest_ext_pert_velocity(self, t, vpert)
      !! author: David A. Minton
      !!
      !! Velocities of the perturbers relative to the host at time t: the time derivative of the spline of
      !! swiftest_ext_pert_position,
      !!
      !! \[ V(\tau) = \frac{1}{\Delta t} \left( h'_{00} R_0 + h'_{10} \Delta t V_0 + h'_{01} R_1 + h'_{11} \Delta t V_1
      !!    \right), \]
      !!
      !! with \( h'_{00} = 6\tau^2 - 6\tau \), \( h'_{10} = 3\tau^2 - 4\tau + 1 \), \( h'_{01} = -h'_{00} \) and
      !! \( h'_{11} = 3\tau^2 - 2\tau \), so that it equals \( V_0 \) and \( V_1 \) at the ends. With self%llinear it is
      !! the constant \( (R_1 - R_0) / \Delta t \).
      implicit none
      ! Arguments
      type(swiftest_ext_pert),  intent(in)  :: self
         !! External perturbers
      real(DP),                 intent(in)  :: t
         !! Time
      real(DP), dimension(:,:), intent(out) :: vpert
         !! Velocity of each perturber relative to the host at time t
      ! Internals
      integer(I4B) :: k
      real(DP)     :: tau, tau2, d00, d10, d11

      if (self%dt == 0.0_DP) then
         do k = 1, self%npert
            vpert(:, k) = self%vbeg(:, k)
         end do
         return
      end if
      tau = min(max((t - self%tbeg) / self%dt, 0.0_DP), 1.0_DP)
      if (self%llinear) then
         do k = 1, self%npert
            vpert(:, k) = (self%rend(:, k) - self%rbeg(:, k)) / self%dt
         end do
      else
         tau2 = tau * tau
         d00 = (6 * tau2 - 6 * tau) / self%dt
         d10 = 3 * tau2 - 4 * tau + 1.0_DP
         d11 = 3 * tau2 - 2 * tau
         do k = 1, self%npert
            vpert(:, k) = d00 * (self%rbeg(:, k) - self%rend(:, k)) + d10 * self%vbeg(:, k) + d11 * self%vend(:, k)
         end do
      end if

      return
   end subroutine swiftest_ext_pert_velocity


   pure module subroutine swiftest_ext_pert_positions_cb(self, t, GMcb, npl, Gmpl, rpl, rpert)
      !! author: David A. Minton
      !!
      !! Positions of the perturbers relative to the central body at time t. The child moves the host as a single body at
      !! the barycenter of this system, while positions here are relative to the central body, which sits at
      !! \( -\sum_j m_j r_j / M \) from the barycenter (M is the total mass), so each perturber's interpolated position
      !! relative to the host is shifted by that offset.
      implicit none
      ! Arguments
      type(swiftest_ext_pert),  intent(in)  :: self
         !! External perturbers
      real(DP),                 intent(in)  :: t
         !! Time
      real(DP),                 intent(in)  :: GMcb
         !! G*mass of the central body
      integer(I4B),             intent(in)  :: npl
         !! Number of massive bodies
      real(DP), dimension(:),   intent(in)  :: Gmpl
         !! G*mass of the massive bodies
      real(DP), dimension(:,:), intent(in)  :: rpl
         !! Heliocentric positions of the massive bodies at time t
      real(DP), dimension(:,:), intent(out) :: rpert
         !! Position of each perturber relative to the central body at time t
      ! Internals
      integer(I4B) :: i, k
      real(DP)     :: GMtot
      real(DP), dimension(NDIM) :: offset

      GMtot = GMcb
      offset(:) = 0.0_DP
      do i = 1, npl
         GMtot = GMtot + Gmpl(i)
         offset(:) = offset(:) + Gmpl(i) * rpl(:, i)
      end do
      offset(:) = offset(:) / GMtot

      call swiftest_ext_pert_position(self, t, rpert)
      do k = 1, self%npert
         rpert(:, k) = rpert(:, k) + offset(:)
      end do

      return
   end subroutine swiftest_ext_pert_positions_cb


   subroutine ext_pert_figure_acc(cb, phase, axis, rpert, afig)
      !! author: David A. Minton
      !!
      !! Acceleration of each perturber caused by the non-spherical part of the central body's gravity (its zonal terms, or
      !! its spherical harmonic field at rotation phase phase), the same field the bodies of this system feel, with the
      !! pole and phase of swiftest_obl_cb_field_frame
      implicit none
      ! Arguments
      class(swiftest_cb),       intent(in)  :: cb
         !! Central body
      real(DP),                 intent(in)  :: phase
         !! Rotation phase of the central body (radians), for a spherical harmonic field
      real(DP), dimension(NDIM), intent(in) :: axis
         !! Pole of the field (any units)
      real(DP), dimension(:,:), intent(in)  :: rpert
         !! Positions of the perturbers relative to the central body
      real(DP), dimension(:,:), intent(out) :: afig
         !! Acceleration of each perturber caused by the central body's figure
      ! Internals
      integer(I4B) :: n
      logical, dimension(:), allocatable :: lall
      logical :: lsaved

      n = size(rpert, 2)
      if (n == 0) return
      if (allocated(cb%c_lm)) then
         call shgrav_acc_points(cb%Gmass, cb%radius, phase, axis, cb%c_lm, rpert, afig)
      else
         lsaved = .true.
         !$ lsaved = .not. omp_in_parallel()
         if (lsaved .and. allocated(mask_work)) call move_alloc(mask_work, lall)
         if (allocated(lall)) then
            if (size(lall) < n) deallocate(lall)
         end if
         if (.not. allocated(lall)) allocate(lall(n))
         lall(1:n) = .true.
         call swiftest_obl_acc(n, cb%Gmass, cb%j2rp2, cb%j4rp4, rpert, lall(1:n), afig, axis * DEG2RAD)
         if (lsaved) call move_alloc(lall, mask_work)
      end if

      return
   end subroutine ext_pert_figure_acc


   module subroutine swiftest_ext_pert_acc(self, t, GMcb, npl, Gmpl, rpl, n, r, lmask, acc, lbary, cb, GU, dUdt)
      !! author: David A. Minton
      !!
      !! Adds the perturbers' tidal acceleration to n bodies, with the perturbers placed relative to the central body by
      !! swiftest_ext_pert_positions_cb.
      !!
      !! When the central body's gravity is not spherical (cb given), each perturber k also pulls on the central body's
      !! figure. The figure pulls perturber k with an acceleration \( a_{\mathrm{fig}}(R_k) \), so the central body takes
      !! the opposite force and accelerates by \( -(G m_k / G M_{cb}) a_{\mathrm{fig}}(R_k) \); every body, relative to
      !! the central body, takes the reflex \( +(G m_k / G M_{cb}) a_{\mathrm{fig}}(R_k) \). This is the same reflex
      !! the central body's figure takes from this system's own massive bodies (see swiftest_obl_acc), and the torque that
      !! goes with it is applied to the central body's spin by swiftest_ext_pert_spin_cb.
      !!
      !! Integrators that kick barycentric velocities (Helio, SyMBA) move the central body by the reflex of the kicks to
      !! the other bodies. For the external field the central body must instead move with the system's barycenter, so for
      !! them (lbary) the mass-weighted mean of the massive bodies' accelerations, \( \bar a = \sum_j m_j a_j / M \), is
      !! subtracted from every kick: the heliocentric accelerations are then exactly the tidal accelerations and the reflex.
      implicit none
      ! Arguments
      type(swiftest_ext_pert),  intent(in)    :: self
         !! External perturbers
      real(DP),                 intent(in)    :: t
         !! Time
      real(DP),                 intent(in)    :: GMcb
         !! G*mass of the central body
      integer(I4B),             intent(in)    :: npl
         !! Number of massive bodies
      real(DP), dimension(:),   intent(in)    :: Gmpl
         !! G*mass of the massive bodies
      real(DP), dimension(:,:), intent(in)    :: rpl
         !! Heliocentric positions of the massive bodies at time t
      integer(I4B),             intent(in)    :: n
         !! Number of bodies to accelerate
      real(DP), dimension(:,:), intent(in)    :: r
         !! Heliocentric positions of the bodies to accelerate
      logical,  dimension(:),   intent(in)    :: lmask
         !! Bodies to accelerate
      real(DP), dimension(:,:), intent(inout) :: acc
         !! Accelerations, to which the perturbers' tidal accelerations are added
      logical,                  intent(in)    :: lbary
         !! Subtract the mass-weighted mean of the massive bodies' tidal accelerations
      class(swiftest_cb),       intent(in),   optional :: cb
         !! Central body, given when its gravity is not spherical. Its field is turned to its rotation phase at t.
      real(DP),                 intent(in),   optional :: GU
         !! The gravitational constant, given with dUdt
      real(DP),                 intent(out),  optional :: dUdt
         !! The rate at which the field changes the energy, with the bodies held still (see swiftest_ext_pert_potential),
         !! when the bodies accelerated are the massive bodies (n = npl, r = rpl)
      ! Internals
      integer(I4B) :: i, k
      real(DP)     :: GMtot, R2, cfac, rate, phase
      real(DP), dimension(NDIM) :: abar, reflex, off, tb, axis
      real(DP), dimension(:,:), allocatable :: work
      integer(I4B) :: np, nwork
      logical :: lsaved

      if ((n == 0) .or. (self%npert == 0)) return
      ! One block of work space: the perturbers' positions, the figure's pull on them, their weighted tidal accelerations
      ! and their velocities, then the tidal accelerations of the bodies
      np = self%npert
      nwork = 4 * np + max(n, npl)
      lsaved = .true.
      !$ lsaved = .not. omp_in_parallel()
      if (lsaved .and. allocated(acc_work)) call move_alloc(acc_work, work)
      if (allocated(work)) then
         if (size(work, 2) < nwork) deallocate(work)
      end if
      if (.not. allocated(work)) allocate(work(NDIM, nwork))
      call tidal_acc(work(:, 1:np), work(:, np + 1:2 * np), work(:, 2 * np + 1:3 * np), work(:, 3 * np + 1:4 * np), &
                     work(:, 4 * np + 1:nwork))
      if (lsaved) call move_alloc(work, acc_work)

      return

   contains

      subroutine tidal_acc(rp, afig, fk, vp, atide)
         !! author: David A. Minton
         !!
         !! The body of swiftest_ext_pert_acc, with its work space
         real(DP), dimension(:,:), intent(inout) :: rp, afig, fk, vp, atide
            !! Work space: the perturbers' positions relative to the central body, the central body figure's acceleration
            !! of each perturber, each perturber's weighted tidal acceleration summed over the bodies, the perturbers'
            !! velocities (each NDIM, npert), and the tidal accelerations of the bodies (NDIM, max(n, npl))


         call swiftest_ext_pert_positions_cb(self, t, GMcb, npl, Gmpl, rpl, rp)

         reflex(:) = 0.0_DP
         if (present(cb)) then
            call cb%field_frame(t, cb%rot, cb%rotphase_at(t), axis, phase)
            call ext_pert_figure_acc(cb, phase * DEG2RAD, axis, rp, afig)
            do k = 1, self%npert
               reflex(:) = reflex(:) + (self%Gmass(k) / GMcb) * afig(:, k)
            end do
         end if

         abar(:) = 0.0_DP
         if (lbary .and. npl > 0) then
            call ext_pert_tidal_all(self, rp, reflex, npl, rpl, atide)
            GMtot = GMcb
            do i = 1, npl
               GMtot = GMtot + Gmpl(i)
               abar(:) = abar(:) + Gmpl(i) * atide(:, i)
            end do
            abar(:) = abar(:) / GMtot
         end if

         if (present(dUdt)) then
            call ext_pert_tidal_all(self, rp, reflex, n, r, atide, lmask, Gmpl, fk)
         else
            call ext_pert_tidal_all(self, rp, reflex, n, r, atide, lmask)
         end if
         do i = 1, n
            if (.not. lmask(i)) cycle
            acc(:, i) = acc(:, i) + atide(:, i) - abar(:)
         end do

         if (present(dUdt)) then
            ! dU/dt = sum_k V_k . [sum_j m_j a_k(x_j) - m_k a_fig(R_k)] about the barycenter (swiftest_ext_pert_potential),
            ! from the tidal terms just computed: the barycenter is at off relative to the central body, a_k(x) about it is
            ! a_k about the central body less a_k(off), and the central body's own term about itself is zero
            call swiftest_ext_pert_velocity(self, t, vp)
            GMtot = GMcb
            off(:) = 0.0_DP
            do i = 1, npl
               GMtot = GMtot + Gmpl(i)
               off(:) = off(:) + Gmpl(i) * rpl(:, i)
            end do
            off(:) = off(:) / GMtot
            rate = 0.0_DP
            do k = 1, self%npert
               R2 = dot_product(rp(:, k), rp(:, k))
               cfac = -self%Gmass(k) / (R2 * sqrt(R2))
               tb(:) = 0.0_DP
               call ext_pert_tidal_point(cfac, R2, rp(1, k), rp(2, k), rp(3, k), off(1), off(2), off(3), tb(1), tb(2), tb(3))
               rate = rate + dot_product(vp(:, k), fk(:, k) - GMtot * tb(:))
               if (present(cb)) rate = rate - self%Gmass(k) * dot_product(vp(:, k), afig(:, k))
            end do
            dUdt = rate / GU
         end if
      end subroutine tidal_acc

   end subroutine swiftest_ext_pert_acc


   pure elemental subroutine ext_pert_tidal_point(cfac, r2p, px, py, pz, rx, ry, rz, ax, ay, az)
      !! The tidal acceleration of one perturber on one body (swiftest_ext_pert_tidal_one.inc)
      implicit none
      include "swiftest_ext_pert_tidal_one.inc"
   end subroutine ext_pert_tidal_point


   pure subroutine ext_pert_tidal_all(self, rp, reflex, n, r, a, lmask, w, fk)
      !! author: David A. Minton
      !!
      !! Tidal accelerations of the perturbers (swiftest_ext_pert_tidal) on a set of bodies, plus a common acceleration:
      !! a(:, i) = reflex + the sum over the perturbers, in their order. The perturbers are taken one at a time over all of
      !! the bodies, with swiftest_ext_pert_tidal written out, so that the loop over the bodies vectorizes; each body still
      !! adds up its terms in the same order.
      implicit none
      ! Arguments
      type(swiftest_ext_pert),  intent(in)  :: self
         !! External perturbers
      real(DP), dimension(:,:), intent(in)  :: rp
         !! Positions of the perturbers relative to the central body
      real(DP), dimension(:),   intent(in)  :: reflex
         !! Acceleration added to every body
      integer(I4B),             intent(in)  :: n
         !! Number of bodies
      real(DP), dimension(:,:), intent(in)  :: r
         !! Positions of the bodies relative to the central body
      real(DP), dimension(:,:), intent(out) :: a
         !! Accelerations (NDIM, n); not set at masked bodies
      logical,  dimension(:),   intent(in), optional :: lmask
         !! Bodies to accelerate (default: all)
      real(DP), dimension(:),   intent(in),  optional :: w
         !! Weights of the bodies, given with fk
      real(DP), dimension(:,:), intent(out), optional :: fk
         !! The weighted sum of each perturber's tidal acceleration over the bodies (NDIM, npert)
      ! Internals
      integer(I4B) :: i, k
      real(DP) :: GM, R2, cfac
      real(DP), dimension(NDIM) :: tk

      do i = 1, n
         a(:, i) = reflex(1:NDIM)
      end do
      do k = 1, self%npert
         GM = self%Gmass(k)
         R2 = dot_product(rp(:, k), rp(:, k))
         cfac = -GM / (R2 * sqrt(R2))
         if (present(fk)) then
            ! Each term is rounded before it is added (swiftest_ext_pert_tidal_one.inc), so the accelerations are the same
            fk(:, k) = 0.0_DP
            do i = 1, n
               if (present(lmask)) then
                  if (.not. lmask(i)) cycle
               end if
               tk(:) = 0.0_DP
               call ext_pert_tidal_one(cfac, R2, rp(1, k), rp(2, k), rp(3, k), r(1, i), r(2, i), r(3, i), &
                                       tk(1), tk(2), tk(3))
               a(:, i) = a(:, i) + tk(:)
               fk(:, k) = fk(:, k) + w(i) * tk(:)
            end do
         else
            do i = 1, n
               if (present(lmask)) then
                  if (.not. lmask(i)) cycle
               end if
               call ext_pert_tidal_one(cfac, R2, rp(1, k), rp(2, k), rp(3, k), r(1, i), r(2, i), r(3, i), &
                                       a(1, i), a(2, i), a(3, i))
            end do
         end if
      end do

      return

   contains

      pure elemental subroutine ext_pert_tidal_one(cfac, r2p, px, py, pz, rx, ry, rz, ax, ay, az)
         !! The tidal acceleration of one perturber on one body (swiftest_ext_pert_tidal_one.inc)
         implicit none
         include "swiftest_ext_pert_tidal_one.inc"
      end subroutine ext_pert_tidal_one

   end subroutine ext_pert_tidal_all


   module subroutine swiftest_ext_pert_spin_cb(nbody_system, param, dt, rpert)
      !! author: David A. Minton
      !!
      !! Turns the central body's spin under the torque of the perturbers on its figure (swiftest_ext_pert_torque_cb), over a
      !! time dt at the current time. For the integrators built on a Kepler drift, the torque is applied in the spin steps
      !! that bracket each orbital step. T+U applies it in its kicks and IAS15 integrates it with the orbits, so for them
      !! (nbody_system%lext_pert_spin_in_orbits) the spin steps leave it out.
      !!
      !! The torque depends on the spin's axis, so the turn is the implicit midpoint rule, L1 = L0 + dt torque(S_mid) with
      !! S_mid the spin of (L0 + L1) / 2, which the same turn with -dt undoes exactly (see swiftest_obl_kick_cb_spin). The
      !! figure of a central body with an attitude turns with it, so only an instantaneous part of its response, which follows
      !! the spin, makes the torque depend on it (swiftest_figure_cb_kick_midpoint).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt
         !! Time over which the torque acts
      real(DP), dimension(:,:),     intent(in), optional :: rpert
         !! The perturbers' positions relative to the central body now, if the caller has them
      ! Internals
      logical                               :: lsaved
      real(DP), dimension(:,:), allocatable :: work

      if (.not. allocated(nbody_system%ext_pert)) return
      ! The bodies stay put through the iteration, and so do the perturbers' positions relative to the central body
      lsaved = .true.
      !$ lsaved = .not. omp_in_parallel()
      if (lsaved .and. allocated(spin_work)) call move_alloc(spin_work, work)
      if (allocated(work)) then
         if (size(work, 2) < nbody_system%ext_pert%npert) deallocate(work)
      end if
      if (.not. allocated(work)) allocate(work(NDIM, nbody_system%ext_pert%npert))
      call spin_turn(work(:, 1:nbody_system%ext_pert%npert))
      if (lsaved) call move_alloc(work, spin_work)

      return

   contains

      subroutine spin_turn(rp)
         !! author: David A. Minton
         !!
         !! The turn of swiftest_ext_pert_spin_cb, with the perturbers' positions in the work space rp
         implicit none
         ! Arguments
         real(DP), dimension(:,:), intent(inout) :: rp !! Work space for the perturbers' positions relative to the central body
         ! Internals
         integer(I4B)              :: iter
         real(DP)                  :: lscale
         real(DP), dimension(NDIM) :: torque, torque_pl, dL0, dLmid, dLnew
         real(DP), dimension(3,3)  :: dtensor
         logical                   :: lactive, lrigid, lchange

         associate(cb => nbody_system%cb)
            if (present(rpert)) then
               rp(:, :) = rpert(:, 1:nbody_system%ext_pert%npert)
            else
               call swiftest_ext_pert_positions_cb(nbody_system%ext_pert, nbody_system%t, cb%Gmass, nbody_system%pl%nbody, &
                                                   nbody_system%pl%Gmass, nbody_system%pl%rh, rp)
            end if
            ! A central body with an attitude first rotates to now. The flag is tested first, as the small-system fast path
            ! calls this at every step
            lrigid = .false.
            if (param%lrigid_rotation) lrigid = cb%is_rigid()
            if (lrigid) call cb%drift_attitude(nbody_system%t)
            call swiftest_ext_pert_torque_cb(nbody_system, param, nbody_system%t, cb%rotphase + cb%phase_twist(), torque, &
                                             lactive, rp)
            if (.not. lactive) return
            if (lrigid) then
               ! Its torque depends on its spin only through the instantaneous part of a figure that responds, which follows
               ! the spin, so the torque is that at the spin in the middle of the turn (swiftest_figure_cb_kick_midpoint).
               ! The massive bodies take no part in this kick
               torque_pl(:) = 0.0_DP
               call swiftest_figure_cb_kick_midpoint(nbody_system, param, dt, .false., rp, torque_pl, torque, dtensor, lchange)
               call swiftest_ext_pert_apply_torque_cb(nbody_system, param, torque, dt)
               return
            end if
            dL0(:) = cb%dL(:)
            dLmid(:) = dL0(:)
            lscale = sqrt(dot_product(cb%L0(:) + dL0(:), cb%L0(:) + dL0(:)))
            do iter = 1, ROUNDOFF_MAXITER
               dLnew(:) = dL0(:) + 0.5_DP * dt * torque(:)
               if (maxval(abs(dLnew(:) - dLmid(:))) <= ROUNDOFF_TOL * lscale) exit
               dLmid(:) = dLnew(:)
               cb%dL(:) = dLmid(:)
               call swiftest_obl_set_cb_rot(cb)
               call swiftest_ext_pert_torque_cb(nbody_system, param, nbody_system%t, cb%rotphase + cb%phase_twist(), torque, &
                                                lactive, rp)
            end do
            ! Back to the spin at the start, which the torque of the middle turns
            cb%dL(:) = dL0(:)
            call swiftest_obl_set_cb_rot(cb)
            call swiftest_ext_pert_apply_torque_cb(nbody_system, param, torque, dt)
         end associate
      end subroutine spin_turn

   end subroutine swiftest_ext_pert_spin_cb


   module subroutine swiftest_ext_pert_torque_cb(nbody_system, param, t, rotphase, torque, lactive, rpert)
      !! author: David A. Minton
      !!
      !! The torque of the perturbers on the central body's figure at time t, with the figure turned to the rotation phase
      !! rotphase. The figure pulls perturber k with an acceleration $a_{\mathrm{fig}}(R_k)$, so the perturber exerts the
      !! torque $-m_k R_k \times a_{\mathrm{fig}}(R_k)$ on the central body, as this system's own massive bodies do
      !! (swiftest_obl_cb_spin_torque). lactive is false, and the torque zero, unless there are perturbers, rotation is
      !! tracked and the central body is non-spherical, spins and has a moment of inertia.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the torque
      real(DP),                     intent(in)    :: rotphase
         !! Rotation phase of the central body at t (degrees)
      real(DP), dimension(NDIM),    intent(out)   :: torque
         !! Torque on the central body's spin
      logical,                      intent(out)   :: lactive
         !! True if the central body's spin takes the torque
      real(DP), dimension(:,:),     intent(in), optional :: rpert
         !! The perturbers' positions relative to the central body at t, if the caller has them
      ! Internals
      integer(I4B) :: k
      logical :: lrigid

      torque(:) = 0.0_DP
      lactive = .false.
      if (.not. allocated(nbody_system%ext_pert)) return
      if (.not. (param%lnon_spherical_cb .and. param%lrotation)) return
      ! The flag is tested first, as the small-system fast path calls this in every kick
      lrigid = .false.
      if (param%lrigid_rotation) lrigid = nbody_system%cb%is_rigid()
      associate(ext_pert => nbody_system%ext_pert, cb => nbody_system%cb, pl => nbody_system%pl, npl => nbody_system%pl%nbody)
         if (ext_pert%npert == 0) return
         if (.not. swiftest_obl_cb_takes_torque(cb, lrigid)) return
         lactive = .true.

         ! The work space of swiftest_ext_pert_acc, as this is called in every kick: the positions of the perturbers
         ! relative to the central body (rp) and their accelerations from its figure (afig)
         block
            real(DP), dimension(:,:), allocatable :: work
            real(DP) :: gk, phase
            real(DP), dimension(NDIM) :: axis
            logical :: lsaved
            lsaved = .true.
            !$ lsaved = .not. omp_in_parallel()
            if (lsaved .and. allocated(acc_work)) call move_alloc(acc_work, work)
            if (allocated(work)) then
               if (size(work, 2) < 2 * ext_pert%npert) deallocate(work)
            end if
            if (.not. allocated(work)) allocate(work(NDIM, 2 * ext_pert%npert))
            associate(rp => work(:, 1:ext_pert%npert), afig => work(:, ext_pert%npert + 1:2 * ext_pert%npert))
               if (present(rpert)) then
                  rp(:, :) = rpert(:, 1:ext_pert%npert)
               else
                  call swiftest_ext_pert_positions_cb(ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, rp)
               end if
               axis(:) = cb%rot(:)
               phase = rotphase
               if (lrigid) call cb%field_frame(t, cb%rot, rotphase, axis, phase)
               call ext_pert_figure_acc(cb, phase * DEG2RAD, axis, rp, afig)
               ! The cross products written out, as the operator is a call into another module
               do k = 1, ext_pert%npert
                  gk = ext_pert%Gmass(k) / param%GU
                  torque(1) = torque(1) - gk * (rp(2, k) * afig(3, k) - rp(3, k) * afig(2, k))
                  torque(2) = torque(2) - gk * (rp(3, k) * afig(1, k) - rp(1, k) * afig(3, k))
                  torque(3) = torque(3) - gk * (rp(1, k) * afig(2, k) - rp(2, k) * afig(1, k))
               end do
            end associate
            if (lsaved) call move_alloc(work, acc_work)
         end block
      end associate

      return
   end subroutine swiftest_ext_pert_torque_cb


   module subroutine swiftest_ext_pert_apply_torque_cb(nbody_system, param, torque, dt)
      !! author: David A. Minton
      !!
      !! Turns the central body's spin under a torque of the perturbers (see swiftest_ext_pert_torque_cb) acting for a time
      !! dt, which may be negative: L1 = L0 + dt torque. The torque is the one in the middle of the turn (the implicit
      !! midpoint rule, see swiftest_ext_pert_spin_cb), which keeps the length of the spin exactly when it is across it.
      !! The change of spin angular momentum is booked in the "external_perturbers" ledger entry. No energy is: the turn
      !! changes the central body's rotational energy, the potential energy of the massive bodies in its field and that of
      !! the perturbers in it (swiftest_ext_pert_potential) by amounts that add up to zero, and the turn is made at a fixed
      !! time, so it changes no explicit time dependence either (issue #288).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(NDIM),    intent(in)    :: torque
         !! Torque on the central body's spin
      real(DP),                     intent(in)    :: dt
         !! Time over which the torque acts
      ! Internals
      real(DP), dimension(NDIM) :: dLturn
      logical :: lbook

      associate(cb => nbody_system%cb)
         lbook = param%lenergy .and. allocated(nbody_system%ledger)
         if (lbook) then
            if (nbody_system%ledger_id_ext_pert == 0) &
               nbody_system%ledger_id_ext_pert = nbody_system%get_ledger_id("external_perturbers")
         end if
         dLturn(:) = dt * torque(:)
         ! The spin is kept as its value at the start plus the change since then, with its length (see
         ! swiftest_obl_keep_cb_spin_length)
         call swiftest_obl_add_cb_spin(cb, dLturn)

         if (lbook) call nbody_system%book_ledger(nbody_system%ledger_id_ext_pert, dL=dLturn(:))
      end associate

      return
   end subroutine swiftest_ext_pert_apply_torque_cb


   module subroutine swiftest_ext_pert_potential(nbody_system, param, t, U, dUdt)
      !! author: David A. Minton
      !!
      !! The potential energy of this system in the field of the external perturbers at time t, and its explicit rate of
      !! change with the bodies held still (issue #288). The forces of swiftest_ext_pert_acc are the gradient of
      !!
      !! \[ U = \sum_k \Big[ \sum_j m_j \phi_k(x_j) + m_k \Phi_{\mathrm{fig}}(R_k - x_{cb}) \Big], \qquad
      !!    \phi_k(x) = -G M_k \left( \frac{1}{|R_k - x|} - \frac{1}{R_k} - \frac{x \cdot R_k}{R_k^3} \right), \]
      !!
      !! where the sum over j takes in the central body as well as the massive bodies, \( x_j \) are positions relative to
      !! the system's barycenter, where the child places the host, \( R_k \) is the position of perturber k relative to it,
      !! and \( \Phi_{\mathrm{fig}} \) is the potential of the central body's non-spherical part (per unit mass). The terms of
      !! \( \phi_k \) taken away from the pull of a point mass are constant or linear in x, so they add nothing to the
      !! forces relative to the barycenter, and they make each \( \phi_k \) of second order in \( x / R_k \), with no
      !! cancellation: with \( q = x \cdot (x - 2 R_k) / R_k^2 \) and \( s = \sqrt{1 + q} \),
      !! \( \phi_k = -(G M_k / R_k) [ g - x^2 / (2 R_k^2) ] \), where \( g = (1+q)^{-1/2} - 1 + q/2 = q^2 (s + 2) /
      !! (2 s (1 + s)^2) \).
      !!
      !! The energy of the system with U in it changes only by the perturbers' motion, at the rate
      !!
      !! \[ \frac{\partial U}{\partial t} = \sum_k V_k \cdot \Big[ \sum_j m_j a_k(x_j) - m_k a_{\mathrm{fig}}(R_k - x_{cb})
      !!    \Big], \]
      !!
      !! with \( V_k \) the perturber's velocity from the spline of swiftest_ext_pert_position, \( a_k \) its tidal
      !! acceleration (swiftest_ext_pert_tidal, which is the same about any origin) and \( a_{\mathrm{fig}} \) the pull of
      !! the figure (ext_pert_figure_acc). The term of \( \phi_k \) linear in x drops out of the rate because
      !! \( \sum_j m_j x_j = 0 \). A kick books dt times this rate (swiftest_util_book_ledger_kick_system): the change of
      !! the momentum conjugate to time in the extended phase space, which the symplectic map conserves with the energy.
      !! The turn of a spherical harmonic field with the central body's rotation phase is not part of the rate, as it is not
      !! for the bodies' own potential energy in that field.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in)  :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(in)  :: param
         !! Current run configuration parameters
      real(DP),                             intent(in)  :: t
         !! Time
      real(DP),                   optional, intent(out) :: U
         !! The potential energy in the perturbers' field
      real(DP),                   optional, intent(out) :: dUdt
         !! Its rate of change with the bodies held still
      ! Internals
      integer(I4B) :: i, k, npl, np
      real(DP) :: GMtot, GMk, mk, Usum, rate, phase
      real(DP), dimension(NDIM) :: offset, x, F, spin_hat, axis
      real(DP), dimension(:,:), allocatable :: R, V, rp, afig
      logical :: lfig

      if (present(U)) U = 0.0_DP
      if (present(dUdt)) dUdt = 0.0_DP
      if (.not. allocated(nbody_system%ext_pert)) return
      associate(ext => nbody_system%ext_pert, cb => nbody_system%cb, pl => nbody_system%pl)
         np = ext%npert
         if (np == 0) return
         npl = 0
         if (allocated(pl%rh)) npl = pl%nbody
         allocate(R(NDIM, np), V(NDIM, np), rp(NDIM, np))
         call swiftest_ext_pert_position(ext, t, R)
         V(:,:) = 0.0_DP
         if (present(dUdt)) call swiftest_ext_pert_velocity(ext, t, V)

         ! The barycenter relative to the central body, over the same bodies as swiftest_ext_pert_positions_cb
         GMtot = cb%Gmass
         offset(:) = 0.0_DP
         do i = 1, npl
            GMtot = GMtot + pl%Gmass(i)
            offset(:) = offset(:) + pl%Gmass(i) * pl%rh(:, i)
         end do
         offset(:) = offset(:) / GMtot

         Usum = 0.0_DP
         rate = 0.0_DP
         do k = 1, np
            GMk = ext%Gmass(k)
            rp(:, k) = R(:, k) + offset(:)
            ! The central body, then the massive bodies, each at its position relative to the barycenter
            x(:) = -offset(:)
            Usum = Usum + cb%mass * tidal_potential(GMk, R(:, k), x)
            F(:) = cb%mass * swiftest_ext_pert_tidal(GMk, R(:, k), x)
            do i = 1, npl
               if (pl%status(i) == INACTIVE) cycle
               x(:) = pl%rh(:, i) - offset(:)
               Usum = Usum + pl%mass(i) * tidal_potential(GMk, R(:, k), x)
               F(:) = F(:) + pl%mass(i) * swiftest_ext_pert_tidal(GMk, R(:, k), x)
            end do
            rate = rate + dot_product(V(:, k), F(:))
         end do

         ! The perturbers in the field of the central body's figure
         lfig = param%lnon_spherical_cb
         if (lfig) then
            allocate(afig(NDIM, np))
            call cb%field_frame(t, cb%rot, cb%rotphase_at(t), axis, phase)
            phase = phase * DEG2RAD
            if (allocated(cb%c_lm)) then
               do k = 1, np
                  mk = ext%Gmass(k) / param%GU
                  Usum = Usum + shgrav_pot_one(cb%Gmass, mk, cb%radius, phase, rp(:, k), cb%c_lm, axis)
               end do
            else
               spin_hat(:) = [0.0_DP, 0.0_DP, 1.0_DP]
               if (dot_product(axis(:), axis(:)) > 0.0_DP) spin_hat(:) = axis(:) / sqrt(dot_product(axis(:), axis(:)))
               do k = 1, np
                  mk = ext%Gmass(k) / param%GU
                  Usum = Usum + swiftest_obl_pot_one(cb%Gmass, mk, cb%j2rp2, cb%j4rp4, dot_product(rp(:, k), spin_hat), &
                                                     1.0_DP / sqrt(dot_product(rp(:, k), rp(:, k))))
               end do
            end if
            if (present(dUdt)) then
               call ext_pert_figure_acc(cb, phase, axis, rp, afig)
               do k = 1, np
                  rate = rate - (ext%Gmass(k) / param%GU) * dot_product(V(:, k), afig(:, k))
               end do
            end if
         end if

         if (present(U)) U = Usum
         if (present(dUdt)) dUdt = rate
      end associate

      return

   contains

      pure function tidal_potential(GM, Rk, xb) result(phi)
         !! The tidal potential per unit mass of a perturber at Rk on a body at xb, both relative to the barycenter, without
         !! cancellation (see above)
         implicit none
         real(DP),                  intent(in) :: GM
         real(DP), dimension(NDIM), intent(in) :: Rk, xb
         real(DP) :: phi
         real(DP) :: R2, x2, q, s, g

         R2 = dot_product(Rk, Rk)
         x2 = dot_product(xb, xb)
         q = (x2 - 2 * dot_product(xb, Rk)) / R2
         s = sqrt(1.0_DP + q)
         g = q * q * (s + 2.0_DP) / (2 * s * (1.0_DP + s)**2)
         phi = -GM / sqrt(R2) * (g - 0.5_DP * x2 / R2)
      end function tidal_potential

   end subroutine swiftest_ext_pert_potential


   module subroutine swiftest_ext_pert_accel_pl(nbody_system, param, t, lbary)
      !! author: David A. Minton
      !!
      !! Adds the external perturbers' tidal acceleration to the massive bodies and records it in the "external_perturbers"
      !! ledger entry, so the kick can book the work it does.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      logical,                      intent(in)    :: lbary
         !! The integrator kicks barycentric velocities
      ! Internals
      real(DP) :: rate

      if (.not. allocated(nbody_system%ext_pert)) return
      associate(pl => nbody_system%pl, cb => nbody_system%cb, npl => nbody_system%pl%nbody)
         if (npl == 0) return
         if (param%lenergy) call nbody_system%begin_ledger_accel(pl)
         if (param%lnon_spherical_cb) then
            if (param%lenergy) then
               call swiftest_ext_pert_acc(nbody_system%ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, npl, pl%rh, &
                                          pl%lmask, pl%ah, lbary, cb=cb, GU=param%GU, dUdt=rate)
            else
               call swiftest_ext_pert_acc(nbody_system%ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, npl, pl%rh, &
                                          pl%lmask, pl%ah, lbary, cb=cb)
            end if
         else
            if (param%lenergy) then
               call swiftest_ext_pert_acc(nbody_system%ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, npl, pl%rh, &
                                          pl%lmask, pl%ah, lbary, GU=param%GU, dUdt=rate)
            else
               call swiftest_ext_pert_acc(nbody_system%ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, npl, pl%rh, &
                                          pl%lmask, pl%ah, lbary)
            end if
         end if
         if (param%lenergy) then
            if (nbody_system%ledger_id_ext_pert == 0) &
               nbody_system%ledger_id_ext_pert = nbody_system%get_ledger_id("external_perturbers")
            call nbody_system%end_ledger_accel(pl, nbody_system%ledger_id_ext_pert)
            ! The perturbers' field is booked by the explicit change of its potential, not by its work (see
            ! swiftest_ext_pert_potential), at the rate computed with the accelerations
            call nbody_system%set_ledger_rate(nbody_system%ledger_id_ext_pert, rate)
         end if
      end associate

      return
   end subroutine swiftest_ext_pert_accel_pl


   module subroutine swiftest_ext_pert_accel_tp(nbody_system, param, t, lbary)
      !! author: David A. Minton
      !!
      !! Adds the external perturbers' tidal acceleration to the test particles. The massive bodies, which set the offset of
      !! the central body from the barycenter, are taken where the test particle kick sees them (rbeg or rend).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      logical,                      intent(in)    :: lbary
         !! The integrator kicks barycentric velocities
      ! Internals
      real(DP), dimension(NDIM, 0) :: rnone
      real(DP), dimension(0)       :: gnone

      if (.not. allocated(nbody_system%ext_pert)) return
      associate(tp => nbody_system%tp, pl => nbody_system%pl, cb => nbody_system%cb, npl => nbody_system%pl%nbody, &
                ntp => nbody_system%tp%nbody)
         if (ntp == 0) return
         if (npl == 0) then
            call tp_acc(0, gnone, rnone)
         else
            call tp_acc(npl, pl%Gmass, pl%r_at(t))
         end if
      end associate

      return

   contains

      subroutine tp_acc(nmassive, Gmpl, rpl)
         !! The test particles' accelerations, with the massive bodies of mass Gmpl at rpl
         implicit none
         integer(I4B),             intent(in) :: nmassive
            !! Number of massive bodies
         real(DP), dimension(:),   intent(in) :: Gmpl
            !! G*mass of the massive bodies
         real(DP), dimension(:,:), intent(in) :: rpl
            !! Heliocentric positions of the massive bodies
         associate(tp => nbody_system%tp, cb => nbody_system%cb)
            if (param%lnon_spherical_cb) then
               call swiftest_ext_pert_acc(nbody_system%ext_pert, t, cb%Gmass, nmassive, Gmpl, rpl, tp%nbody, tp%rh, &
                                          tp%lmask, tp%ah, lbary, cb=cb)
            else
               call swiftest_ext_pert_acc(nbody_system%ext_pert, t, cb%Gmass, nmassive, Gmpl, rpl, tp%nbody, tp%rh, &
                                          tp%lmask, tp%ah, lbary)
            end if
         end associate
      end subroutine tp_acc

   end subroutine swiftest_ext_pert_accel_tp


   subroutine ext_pert_chdir(dir, unit)
      !! author: David A. Minton
      !!
      !! Changes the working directory, and stops the run if it cannot
      implicit none
      ! Arguments
      character(len=*), intent(in) :: dir
         !! Directory to change to
      integer(I4B),     intent(in) :: unit
         !! Unit to report an error on

      if (swiftest_c_chdir(trim(dir) // c_null_char) /= 0) then
         write(unit, *) "External perturbers: cannot change to directory " // trim(dir)
         call base_util_exit(FAILURE, unit)
      end if

      return
   end subroutine ext_pert_chdir


   module procedure swiftest_ext_pert_getcwd
      !! author: David A. Minton
      !!
      !! The working directory of the process
      implicit none
      ! Internals
      character(kind=c_char, len=4096) :: buf
      integer(I4B) :: i

      if (swiftest_c_getcwd(buf, len(buf, kind=c_int)) /= 0) then
         write(*, *) "External perturbers: cannot read the working directory"
         call base_util_exit(FAILURE)
      end if
      i = index(buf, c_null_char)
      if (i == 0) i = len(buf) + 1
      dir = buf(1:i - 1)

      return
   end procedure swiftest_ext_pert_getcwd


   function ext_pert_find(nbody_system, id) result(i)
      !! author: David A. Minton
      !!
      !! Index of the body with a given id in the child: 0 for the central body, -1 if there is none
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in) :: nbody_system
         !! The child's nbody system
      integer(I4B),                 intent(in) :: id
         !! Id to look for
      ! Result
      integer(I4B)                             :: i
         !! Index of the massive body, 0 for the central body, -1 if not found

      if (id == nbody_system%cb%id) then
         i = 0
         return
      end if
      do i = 1, nbody_system%pl%nbody
         if (nbody_system%pl%id(i) == id) return
      end do
      i = -1

      return
   end function ext_pert_find


   function ext_pert_vh(child, i) result(vh)
      !! author: David A. Minton
      !!
      !! Heliocentric velocity of massive body i of the child: with general relativity the child's bodies carry
      !! pseudovelocities, and this is the true velocity, the time derivative of the position, that the spline of
      !! swiftest_ext_pert_position takes at the ends of the step
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(in) :: child
         !! External perturber simulation
      integer(I4B),                  intent(in) :: i
         !! Index of the massive body
      ! Result
      real(DP), dimension(NDIM)                 :: vh
         !! Its true heliocentric velocity

      associate(pl => child%nbody_system%pl)
         if (child%param%lgr_pseudovel) then
            call swiftest_gr_pseudovel2vel(child%param, pl%mu(i), pl%rh(:, i), pl%vh(:, i), vh)
         else
            vh(:) = pl%vh(:, i)
         end if
      end associate

      return
   end function ext_pert_vh


   subroutine ext_pert_capture(child, ext_pert, param, lbeg)
      !! author: David A. Minton
      !!
      !! Records the perturbers' G*mass, positions and velocities relative to the host from the child's current state. At
      !! the start of a step (lbeg) the list of perturbers is rebuilt: the child's central body and all its massive bodies
      !! but the host, or of those only the ones that param%ext_pert_direct names. At the end of the step each perturber is looked up by id; one that the child has discarded during
      !! the step has its mass set to zero for the rest of the step.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(in)    :: child
         !! External perturber simulation
      type(swiftest_ext_pert),       intent(inout) :: ext_pert
         !! External perturbers
      class(swiftest_parameters),    intent(in)    :: param
         !! Run configuration parameters of the perturbed system
      logical,                       intent(in)    :: lbeg
         !! Capture the start of the step rather than its end
      ! Internals
      integer(I4B) :: ihost, i, k, npl, ninherited
      real(DP), dimension(NDIM) :: rhost, vhost

      associate(sys => child%nbody_system, pl => child%nbody_system%pl, cb => child%nbody_system%cb)
         npl = pl%nbody
         ihost = ext_pert_find(sys, param%ext_pert_host_id)
         if (ihost <= 0) then
            write(param%display_unit, *) "External perturbers: the host body (id ", param%ext_pert_host_id, &
                                         ") is not a massive body of the external perturber simulation"
            call base_util_exit(FAILURE, param%display_unit)
         end if
         ninherited = 0
         if (allocated(sys%ext_pert)) ninherited = sys%ext_pert%npert
         rhost(:) = pl%rh(:, ihost)
         vhost(:) = ext_pert_vh(child, ihost)

         if (lbeg) then
            k = merge(1, 0, ldirect(cb%id))
            do i = 1, npl
               if ((i /= ihost) .and. ldirect(pl%id(i))) k = k + 1
            end do
            ext_pert%npert = k + ninherited
            npl = ext_pert%npert
            if (allocated(ext_pert%id)) deallocate(ext_pert%id, ext_pert%Gmass, ext_pert%rbeg, ext_pert%vbeg, &
                                                   ext_pert%rend, ext_pert%vend)
            if (allocated(ext_pert%radius)) deallocate(ext_pert%radius, ext_pert%luminosity)
            allocate(ext_pert%id(npl), ext_pert%Gmass(npl), ext_pert%rbeg(NDIM, npl), ext_pert%vbeg(NDIM, npl), &
                     ext_pert%rend(NDIM, npl), ext_pert%vend(NDIM, npl), ext_pert%radius(npl), ext_pert%luminosity(npl))
            k = 0
            if (ldirect(cb%id)) then
               k = 1
               ext_pert%id(1) = cb%id
               ext_pert%Gmass(1) = cb%Gmass
               ext_pert%radius(1) = cb%radius
               ext_pert%luminosity(1) = cb%luminosity
               ext_pert%rbeg(:, 1) = -rhost(:)
               ext_pert%vbeg(:, 1) = -vhost(:)
            end if
            do i = 1, pl%nbody
               if (i == ihost) cycle
               if (.not. ldirect(pl%id(i))) cycle
               k = k + 1
               ext_pert%id(k) = pl%id(i)
               ext_pert%Gmass(k) = pl%Gmass(i)
               ! Point-mass runs without close-encounter checks do not allocate radii.
               ext_pert%radius(k) = 0.0_DP
               if (allocated(pl%radius)) ext_pert%radius(k) = pl%radius(i)
               ext_pert%luminosity(k) = 0.0_DP
               if (allocated(pl%luminosity)) ext_pert%luminosity(k) = pl%luminosity(i)
               ext_pert%rbeg(:, k) = pl%rh(:, i) - rhost(:)
               ext_pert%vbeg(:, k) = ext_pert_vh(child, i) - vhost(:)
            end do
         else
            do k = 1, ext_pert%npert - ninherited
               i = ext_pert_find(sys, ext_pert%id(k))
               if (i == 0) then
                  ext_pert%rend(:, k) = -rhost(:)
                  ext_pert%vend(:, k) = -vhost(:)
               else if (i > 0) then
                  ext_pert%rend(:, k) = pl%rh(:, i) - rhost(:)
                  ext_pert%vend(:, k) = ext_pert_vh(child, i) - vhost(:)
               else
                  ext_pert%Gmass(k) = 0.0_DP
                  ext_pert%luminosity(k) = 0.0_DP
                  ext_pert%rend(:, k) = ext_pert%rbeg(:, k)
                  ext_pert%vend(:, k) = ext_pert%vbeg(:, k)
               end if
            end do
         end if
         if (ninherited > 0) call inherit_direct(sys%ext_pert, ext_pert%npert - ninherited, sys%t)
      end associate

      return

   contains

      subroutine inherit_direct(outer, first, t)
         !! The outer list already excludes indirect bodies. Translate its origin
         !! from the child's barycenter to this host before fitting the finer spline.
         type(swiftest_ext_pert), intent(in) :: outer
         integer(I4B), intent(in) :: first
         real(DP), intent(in) :: t
         real(DP) :: r(NDIM, outer%npert), v(NDIM, outer%npert), voff(NDIM), gm
         integer(I4B) :: j, idx
         integer(I8B) :: id, depth, stride

         associate(pl => child%nbody_system%pl, cb => child%nbody_system%cb)
            call swiftest_ext_pert_positions_cb(outer, t, cb%Gmass, pl%nbody, pl%Gmass, pl%rh, r)
            call swiftest_ext_pert_velocity(outer, t, v)
            gm = cb%Gmass
            voff = 0.0_DP
            do j = 1, pl%nbody
               gm = gm + pl%Gmass(j)
               voff = voff + pl%Gmass(j) * ext_pert_vh(child, j)
            end do
            voff = voff / gm - vhost
         end associate
         do j = 1, outer%npert
            idx = first + j
            if (lbeg) then
               ! Local ids are nonnegative. Encode an inherited body's source
               ! id and distance beyond the child as -(id * nouter + depth).
               stride = child%nouter
               id = outer%id(j)
               depth = 1
               if (id < 0) then
                  depth = 2 + modulo(-id - 1, stride - 1)
                  id = (-id - 1) / (stride - 1)
               end if
               if (id * stride + depth > huge(0_I4B)) then
                  write(param%display_unit, *) "External perturbers: inherited id exceeds output range"
                  call base_util_exit(FAILURE, param%display_unit)
               end if
               ext_pert%id(idx) = -int(id * stride + depth, I4B)
               ext_pert%Gmass(idx) = outer%Gmass(j)
               ext_pert%radius(idx) = outer%radius(j)
               ext_pert%luminosity(idx) = outer%luminosity(j)
               ext_pert%rbeg(:, idx) = r(:, j) - rhost
               ext_pert%vbeg(:, idx) = v(:, j) + voff
            else
               ext_pert%rend(:, idx) = r(:, j) - rhost
               ext_pert%vend(:, idx) = v(:, j) + voff
            end if
         end do
      end subroutine inherit_direct

      pure logical function ldirect(id)
         !! Whether the body with this id in the child acts on this system directly
         integer(I4B), intent(in) :: id
         ldirect = .true.
         if (allocated(param%ext_pert_direct)) ldirect = any(param%ext_pert_direct(:) == id)
      end function ldirect

   end subroutine ext_pert_capture


   recursive subroutine ext_pert_child_snapshot(child)
      !! author: David A. Minton
      !!
      !! Takes an output frame of the child's current state, once for each of its steps. On Coarray images but the
      !! first, which all step the child alike and leave its files to the first, the child is told that a frame was
      !! taken all the same, so that every copy of it carries on alike. Called from inside the child's directory.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation

      if (child%iloop_frame == child%param%iloop) return
      associate(sys => child%nbody_system, param => child%param)
         if (param%lno_output) then
            call sys%frame_taken()
         else
            if (param%lenergy) call sys%conservation_report(param, lterminal=.false.)
            call child%system_history%take_snapshot(param, sys)
         end if
         child%iloop_frame = param%iloop
         if (allocated(child%outer)) call swiftest_ext_pert_frame(child%outer, sys, param)
      end associate

      return
   end subroutine ext_pert_child_snapshot


   recursive subroutine ext_pert_child_frame(child, unit)
      !! author: David A. Minton
      !!
      !! Takes an output frame of the child's current state from the main simulation's directory
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation
      integer(I4B),                  intent(in)    :: unit
         !! Unit to report an error on

      if (child%iloop_frame == child%param%iloop) return
      call ext_pert_chdir(child%dir, unit)
      call ext_pert_child_snapshot(child)
      call ext_pert_chdir(child%home, unit)

      return
   end subroutine ext_pert_child_frame


   subroutine ext_pert_child_regrid(child, t, dt)
      !! author: David A. Minton
      !!
      !! Starts the child's grid of steps afresh at time t with step dt, for a restart of the main simulation that changed
      !! its step: the child takes one shorter step from the start of its old step, where it was set up, to t, and takes
      !! a frame there, from which a later restart with the new step finds it. Called from inside the child's directory.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation
      real(DP),                      intent(in)    :: t
         !! Time at which the new grid starts
      real(DP),                      intent(in)    :: dt
         !! The child's new step
      ! Internals
      real(DP) :: h

      associate(sys => child%nbody_system, param => child%param)
         h = t - sys%t
         if (abs(h) > 1e-10_DP * abs(dt)) then
            ! A grid of one step of length h from the child's time, as swiftest_step_system sets the time
            param%tgrid = sys%t
            param%iloop = 1
            call child%timer%start()
            call sys%step(param, sys%t, h)
            call sys%discard(param)
            call child%timer%stop()
            child%lstepped = .true.
         end if
         sys%t = t
         param%tgrid = t
         param%dt = dt
         param%tstart = t
         param%istart = 1
         param%iloop = 0
         param%nloops = swiftest_util_nsteps(t, param%tstop, dt)
         param%iout = 0
         child%iloop_frame = -1
         call ext_pert_child_snapshot(child)
      end associate

      return
   end subroutine ext_pert_child_regrid


   recursive subroutine ext_pert_step_child(child, ext_pert, parent)
      !! author: David A. Minton
      !!
      !! Takes one step of the child, as the driver steps a simulation, and stores an output frame at the child's own
      !! output cadence. The main simulation forces frames of the child's state at other times as well (see
      !! swiftest_ext_pert_advance and swiftest_ext_pert_frame). The child is dumped when the main simulation is
      !! (swiftest_ext_pert_dump). Called from inside the child's directory.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation

      type(swiftest_ext_pert), intent(inout) :: ext_pert
      class(swiftest_parameters), intent(in) :: parent

      associate(sys => child%nbody_system, param => child%param, dt => child%param%dt)
         ! As in the driver, param%iloop is the number of the step being taken
         param%iloop = param%iloop + 1
         if (allocated(child%outer)) then
            if (sys%ext_pert%isub >= param%ext_pert_nsub) call swiftest_ext_pert_advance(child%outer, sys, param)
            sys%ext_pert%isub = sys%ext_pert%isub + 1
         end if
         ! Capture after refreshing the outer interval so both endpoints use the
         ! same direct bodies and the same spline, even at a coarse step boundary.
         call ext_pert_capture(child, ext_pert, parent, lbeg=.true.)
         call child%timer%start()
         call sys%step(param, sys%t, dt)
         call sys%discard(param)
         call child%timer%stop()
         child%lstepped = .true.

         if (param%istep_out > 0) then
            param%iout = param%iout + 1
            if (param%iout >= param%istep_out) then
               param%iout = 0
               call ext_pert_child_snapshot(child)
            end if
         end if
      end associate

      return
   end subroutine ext_pert_step_child


   recursive module subroutine swiftest_ext_pert_setup(child, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Reads and initializes the external perturber simulation from its directory and fills the perturbers' states for
      !! the first step. On a restart from a frame of the main simulation at time t, the child restarts from its own frame
      !! at the start of the child step that holds t, which was taken with that frame of the main simulation
      !! (swiftest_ext_pert_advance and swiftest_ext_pert_frame), and takes that step again, so that the perturbers move
      !! exactly as they did in the run that wrote the frame.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation
      class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
         !! The system it perturbs
      class(swiftest_parameters),    intent(inout) :: param
         !! Run configuration parameters of the system it perturbs
      ! Internals
      character(len=:), allocatable :: integrator, param_file_name, display_style
      real(DP) :: dtc, tol, GMsys
      integer(I8B) :: jc
      integer(I4B) :: i, ihost, unit
      logical :: lyaml

      unit = param%display_unit
      child%dir = trim(adjustl(param%ext_pert_dir))
      child%home = swiftest_ext_pert_getcwd()

      call ext_pert_chdir(child%dir, unit)
      integrator = trim(adjustl(param%ext_pert_integrator))
      ! The child's parameter file is param.yaml, or the classic param.in of a child written by an older version
      inquire(file="param.yaml", exist=lyaml)
      if (lyaml) then
         param_file_name = "param.yaml"
      else
         param_file_name = "param.in"
      end if
      display_style = "NESTED"
      ! The child shows its status on the terminal of this run too when this run shows a block for each frame
      if (param%display_style == "CLASSIC") child%echo_unit = OUTPUT_UNIT
      call swiftest_io_get_args(integrator, param_file_name, display_style, from_cli=.false.)
      call child%param%set_integrator(integrator)
      child%param%display_style = display_style
      child%param%lforce_restart = param%lrestart
      call child%param%read_in(param_file_name)

      associate(cp => child%param)
         if (cp%lyorp) then
            ! The YORP tables are held in module variables shared by every simulation in the process
            write(unit, *) "External perturbers: the external perturber simulation cannot use YORP"
            call base_util_exit(FAILURE, unit)
         end if
         tol = 1e-12_DP
         if ((abs(cp%MU2KG - param%MU2KG) > tol * param%MU2KG) .or. (abs(cp%DU2M - param%DU2M) > tol * param%DU2M) .or. &
             (abs(cp%TU2S - param%TU2S) > tol * param%TU2S)) then
            write(unit, *) "External perturbers: the external perturber simulation must use the same units"
            call base_util_exit(FAILURE, unit)
         end if
         dtc = param%ext_pert_nsub * param%dt
         if (param%lregrid) then
            ! A restart that changed the step takes the child from where the run it continues left it, on that run's grid
            ! of child steps, and then on to the restart time, where the new grid starts (ext_pert_child_regrid). The
            ! child's parameters may give either step
            cp%dt = param%ext_pert_nsub * param%dt_prev
            cp%tgrid = param%tgrid_prev
         else
            if (abs(cp%dt - dtc) > 1e-10_DP * abs(dtc)) then
               write(unit, '(A,ES24.16)') "External perturbers: the step of the external perturber simulation must be " // &
                                          "EXT_PERT_NSUB times this one's: ", dtc
               call base_util_exit(FAILURE, unit)
            end if
            ! The child's steps are on this simulation's grid
            cp%tgrid = param%tgrid
         end if

         ! The child runs one of its steps past the end of this simulation (a restart may have moved the end)
         cp%tstop = param%tstop + dtc

         ! Set up the child's loop counters as the driver does
         cp%nloops = swiftest_util_nsteps(cp%tgrid, cp%tstop, cp%dt)
         if (param%lrestart) then
            ! The child restarts from the start of its step that holds this run's restart time
            jc = floor((param%tstart - cp%tgrid) / cp%dt + 1e-6_DP, kind=I8B)
            cp%tstart = cp%tgrid + jc * cp%dt
            if (.not. swiftest_arrow_has_frame(cp%outfile, cp%tstart, cp%dt)) then
               write(unit, *) "External perturbers: the external perturber simulation has no frame at ", cp%tstart, &
                              ", the start of its step that holds the restart time ", param%tstart
               call base_util_exit(FAILURE, unit)
            end if
            cp%istart = jc + 1
         else
            cp%istart = ceiling((cp%tstart - cp%tgrid) / cp%dt + 1.0_DP, kind=I8B)
         end if
         cp%iloop = cp%istart - 1
         cp%nout = 1
         cp%istep = cp%istep_out
         ! The child's own frames are every istep_out of its steps from its start
         cp%iout = 0
         if (cp%istep_out > 0) cp%iout = int(modulo(cp%iloop, int(cp%istep_out, I8B)), I4B)

         call swiftest_util_setup_construct_system(child%nbody_system, cp)
#ifdef COARRAY
         ! Every Coarray image steps its own copy of the child, but only the first writes the child's files. It sets them
         ! up (or, on a restart, cuts them back to the last dump) before the others read them
         child%multi_image = child%multi_image .or. param%lcoarray
         if (child%multi_image) then
            cp%lno_output = (this_image() /= 1)
            if (this_image() /= 1) sync all
         end if
#endif
         call child%nbody_system%initialize(child%system_history, cp)
#ifdef COARRAY
         if (child%multi_image .and. (this_image() == 1)) sync all
#endif
         call child%nbody_system%initialize_addons(child%system_history, cp)
         call swiftest_io_check_backward(cp, unit)
         if (cp%ltides) call swiftest_tides_validate(child%nbody_system, cp)
         child%nbody_system%t = cp%tgrid + cp%iloop * cp%dt
         ! The external perturber simulation has no perturbers of its own, so its figures that respond start now

         if (cp%lext_pert) then
            allocate(child%outer)
            child%outer%multi_image = child%multi_image
            child%outer%echo_unit = child%echo_unit
            call swiftest_ext_pert_setup(child%outer, child%nbody_system, cp)
            child%nouter = 1 + child%outer%nouter
         end if

         ! Initialize the tidal response only once the outer tide raisers are available.
         call swiftest_figure_start(child%nbody_system, cp)
         if (cp%lenergy .and. .not. cp%lno_output) then
            if (cp%lrestart) then
               call child%nbody_system%get_t0_values(cp)
            else
               call child%nbody_system%conservation_report(cp, lterminal=.false.)
            end if
            call child%nbody_system%conservation_report(cp, lterminal=.false.)
         end if
         ! The first dump trims frames at and beyond cp%tstart. On a new grid that cut is the parent's
         ! restart time. Any earlier child frame is already on disk with its original dt and grid origin.
         if (param%lregrid) then
            call ext_pert_child_regrid(child, param%tstart, dtc)
         else
            child%iloop_frame = -1
            call ext_pert_child_snapshot(child)
         end if
      end associate
      call ext_pert_chdir(child%home, unit)

      ! The host should carry the mass of the whole system it stands for
      ihost = ext_pert_find(child%nbody_system, param%ext_pert_host_id)
      if (ihost <= 0) then
         write(unit, *) "External perturbers: the host body (id ", param%ext_pert_host_id, &
                        ") is not a massive body of the external perturber simulation"
         call base_util_exit(FAILURE, unit)
      end if
      ! Each body named to act directly must be one of the child's perturbers
      if (allocated(param%ext_pert_direct)) then
         do i = 1, size(param%ext_pert_direct)
            if ((param%ext_pert_direct(i) == param%ext_pert_host_id) .or. &
                (ext_pert_find(child%nbody_system, param%ext_pert_direct(i)) < 0)) then
               write(unit, *) "External perturbers: EXT_PERT_DIRECT names id ", param%ext_pert_direct(i), &
                              ", which is not the central body or a massive body other than the host in the external ", &
                              "perturber simulation"
               call base_util_exit(FAILURE, unit)
            end if
         end do
      end if
      GMsys = nbody_system%cb%Gmass
      do i = 1, nbody_system%pl%nbody
         GMsys = GMsys + nbody_system%pl%Gmass(i)
      end do
      if (abs(child%nbody_system%pl%Gmass(ihost) - GMsys) > 1e-6_DP * GMsys) then
         write(unit, *) "External perturbers: warning: the host's G*mass in the external perturber simulation, ", &
                        child%nbody_system%pl%Gmass(ihost), ", differs from the total of this system, ", GMsys
      end if

      allocate(nbody_system%ext_pert)
      nbody_system%ext_pert%llinear = param%lext_pert_linear
      nbody_system%ext_pert%nsub = param%ext_pert_nsub

      if (.not. param%lrestart .and. abs(child%nbody_system%t - nbody_system%t) > 1e-6_DP * abs(param%dt)) then
         write(unit, *) "External perturbers: the external perturber simulation starts at ", child%nbody_system%t, &
                        " but this one at ", nbody_system%t
         call base_util_exit(FAILURE, unit)
      end if
      ! Take the child's step that holds this run's start, and count the steps of this run already taken in it
      call swiftest_ext_pert_advance(child, nbody_system, param)
      nbody_system%ext_pert%isub = int(nint((nbody_system%t - nbody_system%ext_pert%tbeg) / param%dt), I4B)

      write(unit, *) "External perturbers: ", trim(child%dir), " (", child%param%integrator_label(), "), ", &
                     nbody_system%ext_pert%npert, " perturbers, ", param%ext_pert_nsub, " steps per perturber step"

      return
   end subroutine swiftest_ext_pert_setup


   recursive module subroutine swiftest_ext_pert_advance(child, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Moves the external perturbers on by one step of the child: records the perturbers at the start of the step,
      !! steps the child, and records them at its end. When the main simulation will take an output frame inside the
      !! step, the child first takes a frame of its state at the start of the step, so that a restart from that frame can
      !! take the child's step again from there (swiftest_ext_pert_setup).
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation
      class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
         !! The system it perturbs
      class(swiftest_parameters),    intent(inout) :: param
         !! Run configuration parameters of the system it perturbs

      integer(I8B) :: next_frame, child_frame

      associate(ext_pert => nbody_system%ext_pert)
         ! A restart needs the left endpoint at every level. Map the earliest upcoming
         ! regular or forced frame onto the coarser grid before advancing past it.
         next_frame = child%inherited_frame
         if (param%istep_out > 0) next_frame = min(next_frame, param%nloops, &
            param%iloop - 1 + param%istep - param%iout)
         child_frame = next_frame / param%ext_pert_nsub
         if (child_frame == child%param%iloop) call ext_pert_child_frame(child, param%display_unit)
         if (allocated(child%outer)) child%outer%inherited_frame = child_frame
         ext_pert%tbeg = child%nbody_system%t
         ext_pert%dt = child%param%dt
         call ext_pert_chdir(child%dir, param%display_unit)
         call ext_pert_step_child(child, ext_pert, param)
         call ext_pert_chdir(child%home, param%display_unit)
         call ext_pert_capture(child, ext_pert, param, lbeg=.false.)
         ext_pert%isub = 0
      end associate

      return
   end subroutine swiftest_ext_pert_advance


   recursive module subroutine swiftest_ext_pert_frame(child, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Called as the main simulation takes each of its output frames. A restart from the frame takes the child from its
      !! own frame at the start of the child step that holds the frame's time. When the frame falls at the end of the
      !! child's step, where the child is now, the child takes its frame here; a frame inside the step had the child take
      !! its frame at the start of the step (swiftest_ext_pert_advance). It is done at every frame, not when the frames
      !! are written to file, so neither simulation depends on when that is.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation
      class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
         !! The system it perturbs
      class(swiftest_parameters),    intent(inout) :: param
         !! Run configuration parameters of the system it perturbs

      if (.not. allocated(child%nbody_system)) return
      if (nbody_system%ext_pert%isub >= param%ext_pert_nsub) call ext_pert_child_frame(child, param%display_unit)

      return
   end subroutine swiftest_ext_pert_frame


   module subroutine swiftest_ext_pert_snapshot(nbody_system, snapshot)
      !! author: David A. Minton
      !!
      !! Records in a snapshot of the main simulation the perturbers' G*mass, radius, and position and velocity relative to
      !! its central body at the snapshot's time, interpolated across the child's step as the forces are (positions by
      !! swiftest_ext_pert_positions_cb, velocities likewise shifted by the velocity of the central body relative to the
      !! barycenter of the system). The snapshot's ext_pert holds them in rbeg and vbeg, with tbeg the snapshot's time.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)    :: nbody_system
         !! The system the perturbers act on
      class(swiftest_nbody_system), intent(inout) :: snapshot
         !! Its snapshot
      ! Internals
      integer(I4B) :: i, k, npl, n
      real(DP)     :: GMtot
      real(DP), dimension(NDIM) :: voffset

      associate(ep => nbody_system%ext_pert, cb => nbody_system%cb, pl => nbody_system%pl)
         n = ep%npert
         allocate(snapshot%ext_pert)
         snapshot%ext_pert%npert = n
         snapshot%ext_pert%nsub = ep%nsub
         snapshot%ext_pert%llinear = ep%llinear
         snapshot%ext_pert%tbeg = nbody_system%t
         snapshot%ext_pert%dt = 0.0_DP
         allocate(snapshot%ext_pert%id(n), snapshot%ext_pert%Gmass(n), snapshot%ext_pert%radius(n), &
                  snapshot%ext_pert%rbeg(NDIM, n), snapshot%ext_pert%vbeg(NDIM, n))
         if (n == 0) return
         snapshot%ext_pert%id(:) = ep%id(1:n)
         snapshot%ext_pert%Gmass(:) = ep%Gmass(1:n)
         snapshot%ext_pert%radius(:) = ep%radius(1:n)
         npl = pl%nbody
         call swiftest_ext_pert_positions_cb(ep, nbody_system%t, cb%Gmass, npl, pl%Gmass, pl%rh, snapshot%ext_pert%rbeg)
         call swiftest_ext_pert_velocity(ep, nbody_system%t, snapshot%ext_pert%vbeg)
         GMtot = cb%Gmass
         voffset(:) = 0.0_DP
         do i = 1, npl
            GMtot = GMtot + pl%Gmass(i)
            voffset(:) = voffset(:) + pl%Gmass(i) * pl%vh(:, i)
         end do
         voffset(:) = voffset(:) / GMtot
         do k = 1, n
            snapshot%ext_pert%vbeg(:, k) = snapshot%ext_pert%vbeg(:, k) + voffset(:)
         end do
      end associate

      return
   end subroutine swiftest_ext_pert_snapshot


   recursive module subroutine swiftest_ext_pert_dump(child, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Writes the external perturber simulation's buffered frames (and its restart file, in its directory) along with the
      !! main simulation's. The child's frames hold all that a restart of the main simulation from any of its frames needs
      !! (swiftest_ext_pert_setup).
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation
      class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
         !! The system it perturbs
      class(swiftest_parameters),    intent(inout) :: param
         !! Run configuration parameters of the system it perturbs

      if (.not. allocated(child%nbody_system)) return
      ! On Coarray images but the first, which all step the child alike, the first writes the child's files
      if (child%param%lno_output) return
      call ext_pert_chdir(child%dir, param%display_unit)
      if (allocated(child%outer)) call swiftest_ext_pert_dump(child%outer, child%nbody_system, child%param)
      call child%nbody_system%dump(child%param, child%system_history)
      call ext_pert_chdir(child%home, param%display_unit)

      return
   end subroutine swiftest_ext_pert_dump


   recursive module subroutine swiftest_ext_pert_report(child)
      !! author: David A. Minton
      !!
      !! Reports the state of the external perturber simulation, to its own log and to the terminal of the run that drives
      !! it if that shows a block for each frame. Called at each output frame of the main simulation, just after the
      !! main report, so that its block nests in the main one. The child reports only if it has taken a step since it last did,
      !! so it never reports more often than either simulation takes frames or it takes steps: with frames farther apart
      !! than its step, every main frame has its child report, a child step or less ahead of it; with frames closer
      !! together, only the frames after a child step do.
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation

      if (.not. allocated(child%nbody_system)) return
      if (allocated(child%outer)) call swiftest_ext_pert_report(child%outer)
      associate(sys => child%nbody_system, cp => child%param)
         if (cp%lno_output) return
         if (sys%status_report%lshown .and. .not. child%lstepped) return
         if (cp%lenergy) call sys%conservation_report(cp, lterminal=.false.)
         if (sys%status_report%lshown) then
            call sys%display_run_information(cp, child%timer, echo_unit=child%echo_unit, echo_title=EXT_PERT_TITLE)
         else
            call sys%display_run_information(cp, child%timer, phase="first", echo_unit=child%echo_unit, &
                                             echo_title=EXT_PERT_TITLE)
         end if
         call child%timer%reset()
         child%lstepped = .false.
      end associate

      return
   end subroutine swiftest_ext_pert_report


   recursive module subroutine swiftest_ext_pert_finish(child)
      !! author: David A. Minton
      !!
      !! Closes the external perturber simulation's log at the end of the run
      implicit none
      ! Arguments
      type(swiftest_ext_pert_child), intent(inout) :: child
         !! External perturber simulation

      if (.not. allocated(child%nbody_system)) return
      if (allocated(child%outer)) call swiftest_ext_pert_finish(child%outer)
      if (child%param%lno_output) then
         ! A Coarray image other than the first writes nothing for the child
         if (child%param%log_output) close(child%param%display_unit)
      else
         ! The last report closes the log
         call child%nbody_system%display_run_information(child%param, child%timer, phase="last", &
                                                         echo_unit=child%echo_unit, echo_title=EXT_PERT_TITLE)
      end if

      return
   end subroutine swiftest_ext_pert_finish

end submodule s_swiftest_ext_pert
