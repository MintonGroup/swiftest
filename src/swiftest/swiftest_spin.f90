! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(swiftest) s_swiftest_spin
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none

contains

   module procedure swiftest_spin_read_yorp
      !! author: David A. Minton
      !!
      !! Read the YORP torque tables of a run once. The tabulated values are dimensionless torque coefficients: the axial
      !! and obliquity torques in units of F R^3 / c, with F the orbit-averaged flux from a light source and R the body's
      !! radius (see swiftest_spin_step_system). The run stops if the file cannot be read or a table is invalid.
      implicit none
      ! Internals
      integer(I4B)          :: unit, ierr, ntables, n, i, j
      real(DP)              :: left, right
      character(len=STRMAX) :: line
      logical               :: lvalid

      open(newunit=unit, file=param%yorp_file, status="old", action="read", iostat=ierr)
      if (ierr /= 0) then
         write(*, '(A)') "Cannot open YORP_FILE " // trim(param%yorp_file)
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if

      lvalid = .false.
      read_tables: block
         read(unit, '(A)', iostat=ierr) line
         if (ierr /= 0) exit read_tables
         ntables = 0
         read(line, *, iostat=ierr) ntables
         if ((ierr /= 0) .or. (ntables < 1)) exit read_tables
         allocate(param%yorp_tables(ntables))

         do i = 1, ntables
            associate(table => param%yorp_tables(i))
               table%name = ""
               table%efficiency = -1.0_DP
               n = 0
               read(unit, '(A)', iostat=ierr) line
               if (ierr /= 0) exit read_tables
               read(line, *, iostat=ierr) table%name, table%efficiency, n
               if (ierr /= 0) exit read_tables
               if ((len_trim(table%name) == 0) .or. (n < 2)) exit read_tables
               if (any(param%yorp_tables(:i - 1)%name == table%name)) exit read_tables
               if (.not. ieee_is_finite(table%efficiency)) exit read_tables
               if (table%efficiency < 0.0_DP) exit read_tables
               allocate(table%tilt(n), table%rate(2, n), table%slope(2, n))
               do j = 1, n
                  read(unit, '(A)', iostat=ierr) line
                  if (ierr /= 0) exit read_tables
                  ! Initialize to sentinel values so a null field cannot leave an undefined value
                  table%tilt(j) = -1.0_DP
                  table%rate(:, j) = huge(1.0_DP)
                  read(line, *, iostat=ierr) table%tilt(j), table%rate(:, j)
                  if (ierr /= 0) exit read_tables
                  if (.not. all(ieee_is_finite([table%tilt(j), table%rate(:, j)]))) exit read_tables
                  if (any(table%rate(:, j) == huge(1.0_DP))) exit read_tables
               end do
               if ((table%tilt(1) /= 0.0_DP) .or. (table%tilt(n) /= 180.0_DP)) exit read_tables
               if (any(table%tilt(2:) <= table%tilt(:n - 1))) exit read_tables

               table%tilt = table%tilt * DEG2RAD
               ! At the poles there is no preferred tilt direction
               table%rate(2, 1) = 0.0_DP
               table%rate(2, n) = 0.0_DP
               table%slope(:, 1) = (table%rate(:, 2) - table%rate(:, 1)) / (table%tilt(2) - table%tilt(1))
               do j = 2, n - 1
                  left = table%tilt(j) - table%tilt(j - 1)
                  right = table%tilt(j + 1) - table%tilt(j)
                  table%slope(:, j) = (right * (table%rate(:, j) - table%rate(:, j - 1)) / left + &
                                      left * (table%rate(:, j + 1) - table%rate(:, j)) / right) / (left + right)
               end do
               table%slope(:, n) = (table%rate(:, n) - table%rate(:, n - 1)) / (table%tilt(n) - table%tilt(n - 1))
            end associate
         end do
         lvalid = .true.
      end block read_tables

      close(unit)
      if (.not. lvalid) then
         write(*, '(A)') "Invalid YORP table in " // trim(param%yorp_file)
         call base_util_exit(FAILURE, param%display_unit)
      end if

      return
   end procedure swiftest_spin_read_yorp


   pure function yorp_rate(table, tilt) result(rate)
      !! author: David A. Minton
      !!
      !! Cubic Hermite interpolation of the axial and tilt YORP torques of a table at a given obliquity.
      implicit none
      ! Arguments
      type(swiftest_yorp_table), intent(in) :: table !! YORP torque table of the body
      real(DP),                  intent(in) :: tilt  !! Obliquity (rad)
      ! Result
      real(DP), dimension(2)                :: rate  !! Axial and tilt torque coefficients
      ! Internals
      real(DP)                              :: u, width
      integer(I4B)                          :: j

      do j = 1, size(table%tilt) - 2
         if (tilt <= table%tilt(j + 1)) exit
      end do
      width = table%tilt(j + 1) - table%tilt(j)
      u = (tilt - table%tilt(j)) / width
      rate(:) = (1.0_DP - u)**2 * ((1.0_DP + 2.0_DP * u) * table%rate(:, j) + u * width * table%slope(:, j)) + &
                u**2 * ((3.0_DP - 2.0_DP * u) * table%rate(:, j + 1) + (u - 1.0_DP) * width * table%slope(:, j + 1))

      return
   end function yorp_rate


   pure function spin_precess(spin, normal, coefficient, dt) result(updated)
      !! author: David A. Minton
      !!
      !! Exact precession of a spin vector about a fixed normal at constant spin speed (swiftest_spin_precess.inc)
      implicit none
      include "swiftest_spin_precess.inc"
   end function spin_precess


   pure subroutine spin_precession_axis(r, v, mu, gmcb, shape, normal, coefficient, lvalid)
      !! author: David A. Minton
      !!
      !! The orbit normal of a body and the constant of the precession of its spin (swiftest_spin_precession_axis.inc)
      implicit none
      include "swiftest_spin_precession_axis.inc"
   end subroutine spin_precession_axis

   module procedure swiftest_spin_finish_pending
      !! author: David A. Minton
      !!
      !! Synchronize the spin at an endpoint before saving it or changing the bodies.
      implicit none
      ! Internals
      real(DP) :: dt

      dt = self%pending_spin_dt
      if (dt == 0.0_DP) return
      self%pending_spin_dt = 0.0_DP
      call swiftest_spin_step_system(self, param, dt)

      return
   end procedure swiftest_spin_finish_pending


   module procedure swiftest_spin_rigid_drift
      !! author: David A. Minton
      !!
      !! Free rigid-body rotation over dt of the massive bodies that have an attitude (pl%attitude nonzero): the exact torque-free
      !! flow (rigid_body_free_flow), the drift of the Lie-Poisson splitting whose kicks are the torques. pl%rot is the
      !! angular velocity in the inertial frame, which the flow takes into the principal frame and back. Bodies without an
      !! attitude are untouched. A figure with an instantaneous part turns in its drift frame instead
      !! (figure_drift_frame), with its angular momentum, and its angular velocity is then that of the angular
      !! momentum in its whole figure.
      implicit none
      ! Internals
      integer(I4B)              :: i, k
      real(DP), dimension(3,3)  :: a
      real(DP), dimension(NDIM) :: w

      real(DP), dimension(4)    :: pq

      associate(pl => self%pl)
         if (.not. allocated(pl%attitude)) return
         do i = 1, pl%nbody
            if (pl%status(i) /= ACTIVE) cycle
            if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) cycle
            k = self%figure_index(pl%id(i))
            if (k > 0) then
               if ((self%figures(k)%core_inertia > 0.0_DP) .or. self%figures(k)%ldrift) then
                  call drift_with_core(i, self%figures(k))
                  cycle
               end if
            end if
            pq = self%figure_principal(pl%id(i))
            a = rigid_body_principal_matrix(pl%attitude(:, i), pq)
            w(:) = pl%rot(:, i)
            w(:) = matmul(w, a) * DEG2RAD
            call rigid_body_free_flow_framed(pl%Ip(:, i), pq, pl%attitude(:, i), w, dt)
            a = rigid_body_principal_matrix(pl%attitude(:, i), pq)
            pl%rot(:, i) = matmul(a, w) * RAD2DEG
         end do
      end associate

      return

   contains

      subroutine drift_with_core(i, fig)
         !! author: David A. Minton
         !!
         !! The drift of a body with a figure: with a fluid core, the friction at the core-mantle boundary over half the
         !! step (rigid_body_core_friction), the free rotation of the mantle, whose moments are those of the body less the
         !! core's, while the core keeps its angular velocity, and the friction over the other half. The energy the
         !! friction takes is booked to the tides. The mantle turns in the drift frame of a figure with an instantaneous
         !! part (mantle_flow).
         implicit none
         integer(I4B),          intent(in)    :: i   !! Index of the massive body
         type(swiftest_figure), intent(inout) :: fig !! Its figure
         real(DP), dimension(NDIM) :: Im, wc, w
         real(DP), dimension(3,3)  :: a
         real(DP)                  :: ke0, ke1
         integer(I4B)              :: id_tides

         associate(pl => self%pl)
            Im(:) = pl%Ip(:, i) - fig%core_inertia
            a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
            w(:) = pl%rot(:, i)
            w(:) = matmul(w, a) * DEG2RAD
            wc = matmul(fig%core_rot(:), a) * DEG2RAD
            if (fig%core_inertia <= 0.0_DP) then
               call mantle_flow(i, fig, Im, w)
               a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
               pl%rot(:, i) = matmul(a, w) * RAD2DEG
               return
            end if
            ke0 = rigid_body_core_energy2(Im, fig%core_inertia, w, wc)
            call rigid_body_core_friction(Im, fig%core_inertia, fig%core_friction, w, wc, dt / 2)
            fig%core_rot(:) = matmul(a, wc) * RAD2DEG
            call mantle_flow(i, fig, Im, w)
            a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
            wc = matmul(fig%core_rot(:), a) * DEG2RAD
            call rigid_body_core_friction(Im, fig%core_inertia, fig%core_friction, w, wc, dt / 2)
            fig%core_rot(:) = matmul(a, wc) * RAD2DEG
            pl%rot(:, i) = matmul(a, w) * RAD2DEG
            ke1 = rigid_body_core_energy2(Im, fig%core_inertia, w, wc)
            if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
            id_tides = self%ledger_id_tides
            if (id_tides > 0) call self%book_ledger(id_tides, dE=0.5_DP * pl%mass(i) * pl%radius(i)**2 * (ke1 - ke0))
         end associate
      end subroutine drift_with_core


      subroutine mantle_flow(i, fig, Im, w)
         !! author: David A. Minton
         !!
         !! The free rotation over dt of the mantle of body i, with the moments Im and the angular velocity w in the
         !! principal frame of its figure, which it leaves in the principal frame at the new attitude: in that frame, or with
         !! its angular momentum in the drift frame of a figure with an instantaneous part (figure_drift_frame)
         implicit none
         integer(I4B),              intent(in)    :: i   !! Index of the massive body
         type(swiftest_figure),     intent(in)    :: fig !! Its figure
         real(DP), dimension(NDIM), intent(in)    :: Im  !! Moments of its mantle
         real(DP), dimension(NDIM), intent(inout) :: w   !! Angular velocity of its mantle, principal frame
         real(DP), dimension(NDIM) :: L
         real(DP), dimension(3,3)  :: a

         associate(pl => self%pl)
            if (.not. fig%ldrift) then
               call rigid_body_free_flow_framed(Im, fig%principal, pl%attitude(:, i), w, dt)
               return
            end if
            a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
            L(:) = Im * w
            L(:) = matmul(a, L)
            call rigid_body_free_flow_momentum(fig%lag_moments - fig%core_inertia, fig%drift_principal, &
                                               pl%attitude(:, i), L, dt, fig%drift_mu, fig%drift_kspin)
            a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
            w(:) = matmul(L, a) / Im(:)
         end associate
      end subroutine mantle_flow

   end procedure swiftest_spin_rigid_drift


   module procedure swiftest_spin_step_system
      !! author: David A. Minton
      !!
      !! Advance the orbit-averaged spin at one endpoint of the outer orbital step.
      !! The orbit and its harmonics determine the forcing through the heliocentric state.
      implicit none
      real(DP) :: r(NDIM), h(NDIM), normal(NDIM), spin(NDIM), old_spin(NDIM), transverse(NDIM), ncs(NDIM)
      real(DP) :: rn, hn, omega, tilt, shape, coefficient, inertia, c_sys, flux
      real(DP) :: rate(2), scale, tilt_mid, omega_mid, omega_new, tilt_new, dE, precession_dt
      integer :: i, j, s, nsrc, npl, id_yorp, id_prec, id_ext
      logical :: lvalid, lrigid
      real(DP), dimension(:,:), allocatable :: rpert, rsrc, vsrc
      real(DP), dimension(:), allocatable :: lum, rad_src, gm_src
      integer(I4B), dimension(:), allocatable :: src_id
      real(DP) :: r_src(NDIM), v_src(NDIM), normal_src(NDIM), mu_src, a_inv_src, GMhost

      id_prec = 0
      id_yorp = 0
      if (param%lenergy) then
         if (self%ledger_id_spin_precession == 0) self%ledger_id_spin_precession = self%get_ledger_id("spin_precession")
         id_prec = self%ledger_id_spin_precession
         if (param%lyorp) then
            if (self%ledger_id_yorp == 0) self%ledger_id_yorp = self%get_ledger_id("yorp")
            id_yorp = self%ledger_id_yorp
         end if
      end if

      ! External perturbers torque the figures of the bodies too: their positions relative to the central body now
      id_ext = 0
      if (allocated(self%ext_pert)) then
         if (self%ext_pert%npert > 0) then
            allocate(rpert(NDIM, self%ext_pert%npert))
            call swiftest_ext_pert_positions_cb(self%ext_pert, self%t, self%cb%Gmass, self%pl%nbody, self%pl%Gmass, &
                                                self%pl%rh, rpert)
            if (param%lenergy) then
               if (self%ledger_id_ext_pert == 0) self%ledger_id_ext_pert = self%get_ledger_id("external_perturbers")
               id_ext = self%ledger_id_ext_pert
            end if
         end if
      end if

      ! The light sources for YORP, with their positions relative to the central body now
      nsrc = 0
      if (param%lyorp) then
         call swiftest_radiation_sources(self, self%t, .false., nsrc, rsrc, lum, rad_src, vsrc=vsrc, src_id=src_id, &
                                         gm_src=gm_src)
         ! The speed of light in simulation units
         c_sys = real(einsteinC * param%TU2S / param%DU2M, DP)
         npl = 0
         if (allocated(self%pl)) npl = self%pl%nbody
         GMhost = self%cb%Gmass
         if (npl > 0) GMhost = GMhost + sum(self%pl%Gmass(1:npl), mask=self%pl%lmask(1:npl))
      end if

      associate(pl => self%pl)
         do i = 1, pl%nbody
            if (pl%status(i) /= ACTIVE .or. pl%ldiscard(i)) cycle
            ! A body with an attitude is not precessed on average: the torques act on its actual figure
            ! (swiftest_figure_kick_system, #291)
            lrigid = .false.
            if (param%lrigid_rotation) then
               lrigid = rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))
               if (lrigid .and. (.not. param%lyorp)) cycle
            end if
            shape = 0.0_DP
            if (all(ieee_is_finite(pl%Ip(:, i)))) then
               if (pl%Ip(3, i) > 0.0_DP) shape = 1.0_DP - 0.5_DP * sum(pl%Ip(:2, i)) / pl%Ip(3, i)
            end if
            if (shape == 0.0_DP .and. .not. param%lyorp) cycle
            spin = pl%rot(:, i) * DEG2RAD
            if (.not. all(ieee_is_finite(spin))) cycle
            omega = sqrt(dot_product(spin, spin))
            if (omega <= tiny(omega)) cycle
            r = pl%rh(:, i)
            call spin_precession_axis(r, pl%vh(:, i), self%cb%Gmass + pl%Gmass(i), self%cb%Gmass, shape, normal, &
                                      coefficient, lvalid)
            if (.not. lvalid) cycle
            inertia = 0.0_DP
            if (allocated(pl%radius)) inertia = pl%Ip(3, i) * pl%mass(i) * pl%radius(i)**2
            if (.not. ieee_is_finite(inertia)) inertia = 0.0_DP

            precession_dt = dt
            if (param%lyorp) precession_dt = 0.5_DP * dt
            if (coefficient /= 0.0_DP .and. .not. lrigid) then
               old_spin = spin
               spin = spin_precess(spin, normal, coefficient, precession_dt)
               if (id_prec > 0) call self%book_ledger(id_prec, dL=inertia * (spin - old_spin))
               if (allocated(rpert)) call precess_external(spin)
               pl%rot(:, i) = spin * RAD2DEG
            end if

            if (.not. param%lyorp) cycle
            apply_yorp: block
               if (inertia <= 0.0_DP .or. pl%radius(i) <= 0.0_DP .or. pl%mass(i) <= 0.0_DP) exit apply_yorp
               ! Body ids are stable through spills, fills and reordering, so the table of each body is found by name once
               if (.not. allocated(self%yorp_table_of_id)) then
                  allocate(self%yorp_table_of_id(0:max(pl%id(i), 1023)))
                  self%yorp_table_of_id(:) = -1
               else if (pl%id(i) > ubound(self%yorp_table_of_id, 1)) then
                  block
                     integer(I4B), allocatable :: grown(:)
                     allocate(grown(0:2 * pl%id(i)))
                     grown(:) = -1
                     grown(0:ubound(self%yorp_table_of_id, 1)) = self%yorp_table_of_id(:)
                     call move_alloc(grown, self%yorp_table_of_id)
                  end block
               end if
               if (self%yorp_table_of_id(pl%id(i)) < 0) then
                  do j = 1, size(param%yorp_tables)
                     if (param%yorp_tables(j)%name == pl%info(i)%name) exit
                  end do
                  if (j > size(param%yorp_tables)) j = 0
                  self%yorp_table_of_id(pl%id(i)) = j
               end if
               j = self%yorp_table_of_id(pl%id(i))
               if (j == 0) exit apply_yorp

               associate(table => param%yorp_tables(j))
                  ! The tabulated coefficients are torques in units of F R^3 / c, with R the body's radius and F the flux
                  ! of a light source averaged over the orbit along which its direction turns, L / (4 pi a^2 sqrt(1-e^2)),
                  ! with the obliquity measured from that orbit's normal: for the central body, the body's own orbit; for
                  ! any other source, the orbit of the central body about it (as the planet's year sets a satellite's
                  ! seasons under the Sun), as for the seasonal Yarkovsky force. Each source adds its own torque, one
                  ! after another, and the polar moment of inertia turns it into an angular acceleration.
                  do s = 1, nsrc
                     if (src_id(s) == i .or. lum(s) <= 0.0_DP) cycle ! A body does not torque itself with its own light
                     if (src_id(s) == 0) then
                        r_src(:) = pl%rh(:, i)
                        v_src(:) = pl%vh(:, i)
                        mu_src = self%cb%Gmass + pl%Gmass(i)
                     else
                        r_src(:) = -rsrc(:, s)
                        v_src(:) = -vsrc(:, s)
                        if (src_id(s) > 0) then
                           mu_src = self%cb%Gmass + gm_src(s)
                        else
                           mu_src = GMhost + gm_src(s)
                        end if
                     end if
                     rn = sqrt(dot_product(r_src, r_src))
                     if (rn <= 0.0_DP .or. mu_src <= 0.0_DP) cycle
                     a_inv_src = 2.0_DP / rn - dot_product(v_src, v_src) / mu_src
                     if (a_inv_src <= 0.0_DP) cycle
                     h = r_src .cross. v_src
                     hn = sqrt(dot_product(h, h))
                     if (hn <= 0.0_DP) cycle
                     normal_src = h / hn
                     ! a^2 sqrt(1 - e^2) = h a^(3/2) / sqrt(mu), without subtracting e^2 from 1
                     flux = lum(s) * sqrt(mu_src * a_inv_src**3) / (4.0_DP * PI * hn)
                     scale = table%efficiency * flux * pl%radius(i)**3 / (c_sys * inertia)
                     if (scale == 0.0_DP) cycle
                     old_spin = spin
                     omega = sqrt(dot_product(spin, spin))
                     if (omega <= tiny(omega)) exit
                     spin = spin / omega
                     transverse = spin - dot_product(spin, normal_src) * normal_src
                     ncs = normal_src .cross. spin
                     tilt = atan2(sqrt(dot_product(ncs, ncs)), dot_product(spin, normal_src))
                     rate = scale * yorp_rate(table, tilt)
                     ! Integrate angular speed and tilt with the explicit midpoint rule at a fixed orbit.
                     omega_mid = omega + 0.5_DP * dt * rate(1)
                     if (omega_mid <= 0.0_DP) then
                        spin = 0.0_DP
                     else
                        tilt_mid = max(0.0_DP, min(PI, tilt + 0.5_DP * dt * rate(2) / omega))
                        rate = scale * yorp_rate(table, tilt_mid)
                        omega_new = max(0.0_DP, omega + dt * rate(1))
                        if (sqrt(dot_product(transverse, transverse)) > 16 * epsilon(1.0_DP)) then
                           tilt_new = max(0.0_DP, min(PI, tilt + dt * rate(2) / omega_mid))
                           spin = cos(tilt_new) * normal_src &
                                  + sin(tilt_new) * (transverse / sqrt(dot_product(transverse, transverse)))
                        end if
                        spin = omega_new * spin
                     end if
                     pl%rot(:, i) = spin * RAD2DEG
                     if (id_yorp > 0) then
                        dE = 0.5_DP * inertia * dot_product(spin - old_spin, spin + old_spin)
                        call self%book_ledger(id_yorp, dE=dE, dL=inertia * (spin - old_spin))
                     end if
                  end do
               end associate
            end block apply_yorp
            if (coefficient /= 0.0_DP .and. .not. lrigid) then
               old_spin = pl%rot(:, i) * DEG2RAD
               spin = spin_precess(old_spin, normal, coefficient, precession_dt)
               if (id_prec > 0) call self%book_ledger(id_prec, dL=inertia * (spin - old_spin))
               if (allocated(rpert)) call precess_external(spin)
               pl%rot(:, i) = spin * RAD2DEG
            end if
         end do
      end associate

      ! The perturbers' torque on the central body's figure, unless the orbital step applies it
      if (allocated(self%ext_pert) .and. (.not. self%lext_pert_spin_in_orbits)) &
         call swiftest_ext_pert_spin_cb(self, param, dt)

      return

   contains

      subroutine precess_external(spin)
         !! Precess the spin of body i under the instantaneous torque of each external perturber k on its figure,
         !! \( 3 G m_k (C - A) (\hat s \cdot \hat d)(\hat d \times \hat s) / d^3 \), with \( d \) the perturber's
         !! position relative to the body. That is a precession about \( \hat d \) with coefficient
         !! \( -3 G m_k / d^3 \) times the body's shape factor; its average over a circular orbit is the orbit-averaged
         !! precession about the orbit normal used for the central body.
         implicit none
         real(DP), dimension(NDIM), intent(inout) :: spin
            !! Spin of body i (rad per time unit)
         integer(I4B) :: k
         real(DP) :: dn
         real(DP), dimension(NDIM) :: d, before

         before(:) = spin(:)
         do k = 1, self%ext_pert%npert
            d(:) = rpert(:, k) - self%pl%rh(:, i)
            dn = sqrt(dot_product(d, d))
            if (dn <= 0.0_DP) cycle
            spin = spin_precess(spin, d / dn, -3.0_DP * self%ext_pert%Gmass(k) / dn**3 * shape, precession_dt)
         end do
         if (id_ext > 0) call self%book_ledger(id_ext, dL=inertia * (spin - before))

         return
      end subroutine precess_external

   end procedure swiftest_spin_step_system

end submodule s_swiftest_spin
