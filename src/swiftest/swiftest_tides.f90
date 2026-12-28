! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_tides
   !! Equilibrium tides raised on the central body and the massive bodies, applied as an operator that brackets the
   !! orbital step of any integrator.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   ! Per-body work arrays of swiftest_tides_step_system (index 0 is the central body). They are kept between calls because
   ! gfortran puts automatic arrays on the heap, and a few allocations a step are a large part of a small system's step.
   real(DP), dimension(:),   allocatable, save :: tide_mass, tide_radius, tide_inertia, tide_response, tide_quality
   real(DP), dimension(:,:), allocatable, save :: tide_position, tide_velocity
   logical,  dimension(:),   allocatable, save :: tide_linteract

contains

   module subroutine swiftest_tides_validate(self, param)
      !! author: David A. Minton
      !!
      !! Check the tidal parameters of every body before the run starts. A nonzero dissipation parameter (`tlag` for the
      !! constant-time-lag model, `Q` for the constant-Q model) opts a body into the selected equilibrium tide, which then
      !! needs a positive Love number, mass, radius and polar moment of inertia, and a finite spin.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B)                             :: i
      logical                                  :: lenabled, lconstant_q
      real(DP)                                 :: central_dissipation
      real(DP), dimension(self%pl%nbody)       :: dissipation
      character(len=STRMAX)                    :: parameter_name

      lconstant_q = param%itide_model == TIDE_MODEL_CONSTANT_Q
      associate(cb => self%cb, pl => self%pl)
         if (lconstant_q) then
            parameter_name = "Q"
            central_dissipation = cb%Q
            if (pl%nbody > 0) dissipation(:) = pl%Q(1:pl%nbody)
         else
            parameter_name = "tidal_time_lag"
            central_dissipation = cb%tlag
            if (pl%nbody > 0) dissipation(:) = pl%tlag(1:pl%nbody)
         end if
         if (len_trim(param%tide_pairs_file) > 0) call read_pairs()
         if (.not. ieee_is_finite(central_dissipation) .or. .not. all(ieee_is_finite(dissipation))) then
            write(*, '(A)') trim(parameter_name) // " must be finite."
            call base_util_exit(FAILURE, param%display_unit)
            return
         end if
         lenabled = (central_dissipation /= 0.0_DP) .or. any(dissipation /= 0.0_DP)
         if (.not. lenabled) return
         if (.not. param%lclose) then
            ! Body radii are only kept when close encounters are checked
            write(*, '(A)') "N-body tidal dissipation requires CHK_CLOSE."
            call base_util_exit(FAILURE, param%display_unit)
            return
         end if

         call validate_body(cb%info%name, central_dissipation, cb%k2, cb%mass, cb%radius, cb%Ip(3), cb%rot)
         do i = 1, pl%nbody
            call validate_body(pl%info(i)%name, dissipation(i), pl%k2(i), pl%mass(i), pl%radius(i), pl%Ip(3, i), &
                               pl%rot(:, i))
         end do
      end associate

      return

   contains

      subroutine read_pairs()
         use, intrinsic :: iso_fortran_env, only: error_unit
         !! Files use seconds for lags so a change of simulation units keeps their meaning.
         integer(I4B) :: unit, ios, n, p, b, j
         real(DP) :: value
         character(STRMAX) :: model
         open(newunit=unit, file=param%tide_pairs_file, status="old", action="read", iostat=ios)
         if (ios /= 0) goto 900
         read(unit,*,iostat=ios) model, n
         if (ios /= 0) goto 900
         if (model /= param%tide_model .or. n < 1) goto 900
         if (allocated(param%tide_ids)) deallocate(param%tide_ids,param%tide_factor)
         allocate(param%tide_ids(2,n),param%tide_factor(n))
         central_dissipation = 0
         dissipation = 0
         do p = 1, n
            read(unit,*,iostat=ios) param%tide_ids(:,p), value
            if (ios /= 0) goto 900
            if (value <= 0 .or. .not. ieee_is_finite(value)) goto 900
            b = param%tide_ids(1,p)
            if (b == param%tide_ids(2,p) .or. any(param%tide_ids(:,p)<0)) goto 900
            do j = 1,p-1
               if (all(param%tide_ids(:,p)==param%tide_ids(:,j))) goto 900
            end do
            if (lconstant_q) then
               param%tide_factor(p) = 1.0_DP/value
            else
               param%tide_factor(p) = value/param%TU2S
            end if
            ! Missing ids can represent bodies removed before a restart.
            if (b == 0) then
               central_dissipation = value
            else
               j = findloc(self%pl%id(:self%pl%nbody),b,dim=1)
               if (j > 0) dissipation(j) = value
            end if
         end do
         close(unit)
         return
900      write(ERROR_UNIT,'(A)') "Invalid directed tide pairs or incompatible TIDE_MODEL in "//trim(param%tide_pairs_file)
         call base_util_exit(FAILURE,param%display_unit)
      end subroutine read_pairs

      subroutine validate_body(name, body_dissipation, love, mass, radius, inertia, spin)
         !! author: David A. Minton
         !!
         !! Stop the run if a dissipating body lacks a parameter the tide needs.
         implicit none
         ! Arguments
         character(len=*),          intent(in) :: name             !! Body name
         real(DP),                  intent(in) :: body_dissipation !! Time lag or quality factor of the body
         real(DP),                  intent(in) :: love             !! Love number $k_2$
         real(DP),                  intent(in) :: mass             !! Body mass
         real(DP),                  intent(in) :: radius           !! Body radius
         real(DP),                  intent(in) :: inertia          !! Polar principal moment of inertia, $C/(MR^2)$
         real(DP), dimension(NDIM), intent(in) :: spin             !! Spin vector (deg / TU)

         if (body_dissipation == 0.0_DP) return
         if (all(ieee_is_finite([love, mass, radius, inertia, spin]))) then
            if (min(body_dissipation, love, mass, radius, inertia) > 0.0_DP) return
         end if
         write(*, '(A)') trim(name) // ": tides require positive " // trim(parameter_name) // &
                         ", k2, mass, radius and Ip(3), and a finite spin."
         call base_util_exit(FAILURE, param%display_unit)

         return
      end subroutine validate_body

   end subroutine swiftest_tides_validate


   module subroutine swiftest_tides_step_system(self, param, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Advance the tides raised on each dissipating massive body, the central body included, by the other massive bodies
      !! over `dt`. The operator works on the heliocentric state that every integrator holds between steps, so it can
      !! bracket the orbital step of any of them. The pair updates run in reverse order at the end of the step, so that the
      !! two half-step applications are symmetric. Afterward the integrator is told which parts of its state are stale.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt    !! Time over which the tides act
      logical,                      intent(in)    :: lbeg  !! True at the start of the orbital step, false at its end
      ! Internals
      integer(I4B)                                    :: i, j, first, last, stride, npl, p, source_id, target_id
      real(DP), dimension(NDIM)                       :: spin, spin0, delta_spin_momentum
      real(DP)                                        :: heat, pair_response
      logical                                         :: lconstant_q

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         if (npl == 0) return
         lconstant_q = param%itide_model == TIDE_MODEL_CONSTANT_Q
         if (allocated(tide_mass)) then
            if (ubound(tide_mass, 1) < npl) deallocate(tide_mass, tide_radius, tide_inertia, tide_response, tide_quality, &
                                                       tide_position, tide_velocity, tide_linteract)
         end if
         if (.not. allocated(tide_mass)) then
            allocate(tide_mass(0:2 * npl), tide_radius(0:2 * npl), tide_inertia(0:2 * npl), tide_response(0:2 * npl), &
                     tide_quality(0:2 * npl), tide_position(NDIM, 0:2 * npl), tide_velocity(NDIM, 0:2 * npl), &
                     tide_linteract(0:2 * npl))
         end if
         associate(mass => tide_mass, radius => tide_radius, inertia => tide_inertia, response => tide_response, &
                   quality => tide_quality, position => tide_position, velocity => tide_velocity, linteract => tide_linteract)
            if (allocated(param%tide_ids)) then
               response(0) = cb%k2
               response(1:npl) = pl%k2(1:npl)
            else if (lconstant_q) then
               if ((cb%Q == 0.0_DP) .and. all(pl%Q(1:npl) == 0.0_DP)) return
               quality(0) = cb%Q
               quality(1:npl) = pl%Q(1:npl)
               response(0) = cb%k2
               response(1:npl) = pl%k2(1:npl)
               where (quality(0:npl) > 0.0_DP)
                  response(0:npl) = response(0:npl) / quality(0:npl)
               elsewhere
                  response(0:npl) = 0.0_DP
               end where
            else
               if ((cb%tlag == 0.0_DP) .and. all(pl%tlag(1:npl) == 0.0_DP)) return
               response(0) = cb%k2 * cb%tlag
               response(1:npl) = pl%k2(1:npl) * pl%tlag(1:npl)
            end if
            ! A body whose figure responds (#291) raises its tides through its figure instead
            if (param%lfigure_response) then
               if (self%figure_cb > 0) response(0) = 0.0_DP
               do i = 1, npl
                  j = self%figure_index(pl%id(i))
                  if (j == 0) cycle
                  if (self%figures(j)%lresponse) response(i) = 0.0_DP
               end do
            end if

            mass(0) = cb%mass
            mass(1:npl) = pl%mass(1:npl)
            radius(0) = cb%radius
            radius(1:npl) = pl%radius(1:npl)
            inertia(0) = cb%Ip(3)
            inertia(1:npl) = pl%Ip(3, 1:npl)
            position(:, 0) = 0.0_DP
            position(:, 1:npl) = pl%rh(:, 1:npl)
            velocity(:, 0) = 0.0_DP
            velocity(:, 1:npl) = pl%vh(:, 1:npl)
            linteract(0) = .true.
            linteract(1:npl) = (pl%status(1:npl) == ACTIVE) .and. (.not. pl%ldiscard(1:npl)) .and. (mass(1:npl) > 0.0_DP)
            first = merge(0, npl, lbeg)
            last = merge(npl, 0, lbeg)
            stride = merge(1, -1, lbeg)
            heat = 0.0_DP

            do i = first, last, stride
               if ((.not. linteract(i)) .or. (response(i) <= 0.0_DP)) cycle
               if (i == 0) then
                  spin(:) = cb%rot(:) * DEG2RAD
               else
                  spin(:) = pl%rot(:, i) * DEG2RAD
               end if
               spin0(:) = spin(:)
               delta_spin_momentum(:) = 0.0_DP
               do j = first, last, stride
                  if ((i == j) .or. (.not. linteract(j))) cycle
                  pair_response = response(i)
                  if (allocated(param%tide_ids)) then
                     source_id = 0
                     target_id = 0
                     if (i > 0) source_id = pl%id(i)
                     if (j > 0) target_id = pl%id(j)
                     do p = 1,size(param%tide_factor)
                        if (param%tide_ids(1,p)==source_id .and. param%tide_ids(2,p)==target_id) exit
                     end do
                     if (p > size(param%tide_factor)) cycle
                     pair_response = response(i)*param%tide_factor(p)
                  else if (lconstant_q .and. (i /= 0) .and. (j /= 0)) then
                     ! Orbit averaging requires an identified binary. Keep the central pairs as the default.
                     cycle
                  end if
                  call swiftest_tides_pair(param, mass(i), radius(i), inertia(i), pair_response, mass(j), dt, &
                                           position(:, i), position(:, j), velocity(:, i), velocity(:, j), spin, &
                                           delta_spin_momentum, heat)
               end do
               ! The central body's spin is kept as its value at the start plus the change since then, with its length
               ! (see swiftest_obl_keep_cb_spin_length). For a body only the change is converted back to degrees:
               ! rot * DEG2RAD * RAD2DEG is not rot, and the round trip raises it by about 2e-17 of itself on average.
               if (i == 0) then
                  call swiftest_obl_add_cb_spin(cb, delta_spin_momentum)
               else
                  pl%rot(:, i) = pl%rot(:, i) + (spin(:) - spin0(:)) * RAD2DEG
               end if
            end do

            ! Restore the heliocentric frame after the central body took its share of the impulse
            do i = 1, npl
               if (linteract(i)) pl%vh(:, i) = velocity(:, i) - velocity(:, 0)
            end do
            do i = 1, tp%nbody
               if (tp%status(i) == ACTIVE) tp%vh(:, i) = tp%vh(:, i) - velocity(:, 0)
            end do
            if (lconstant_q) then
               do i = 1, npl
                  if (linteract(i)) pl%rh(:, i) = position(:, i) - position(:, 0)
               end do
               do i = 1, tp%nbody
                  if (tp%status(i) == ACTIVE) tp%rh(:, i) = tp%rh(:, i) - position(:, 0)
               end do
            end if
         end associate
         call self%mark_state_changed(param, lpositions=lconstant_q)
         if (param%lenergy) then
            if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
            call self%book_ledger(self%ledger_id_tides, dE=-heat)
         end if
      end associate

      return
   end subroutine swiftest_tides_step_system


   module subroutine swiftest_tides_pair(param, source_mass, source_radius, source_Ip, source_response, target_mass, dt, &
                                         rsource, rtarget, vsource, vtarget, spin, delta_spin_momentum, heat)
      !! author: David A. Minton
      !!
      !! The tide raised on the source body by the target body over `dt`, in the model the run selects
      !! (param%itide_model): the constant-time-lag tide of Eggleton, Kiseleva & Hut, or the orbit-averaged constant-Q tide
      !! of Cheng, Lee & Peale. This is the one tidal kernel of Swiftest, used for every pair of bodies the tides act on.
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in)    :: param               !! Current run configuration parameters
      real(DP),                   intent(in)    :: source_mass         !! Mass of the body the tide is raised on
      real(DP),                   intent(in)    :: source_radius       !! Radius of the source
      real(DP),                   intent(in)    :: source_Ip           !! Normalized polar moment of inertia of the source
      real(DP),                   intent(in)    :: source_response     !! $k_2 / Q$ (constant Q) or $k_2 \tau$ (time lag)
      real(DP),                   intent(in)    :: target_mass         !! Mass of the body that raises the tide
      real(DP),                   intent(in)    :: dt                  !! Time over which the tide acts
      real(DP), dimension(NDIM),  intent(inout) :: rsource             !! Position of the source
      real(DP), dimension(NDIM),  intent(inout) :: rtarget             !! Position of the target
      real(DP), dimension(NDIM),  intent(inout) :: vsource             !! Velocity of the source
      real(DP), dimension(NDIM),  intent(inout) :: vtarget             !! Velocity of the target
      real(DP), dimension(NDIM),  intent(inout) :: spin                !! Spin vector of the source (rad / TU)
      real(DP), dimension(NDIM),  intent(inout) :: delta_spin_momentum !! Accumulated spin angular momentum change
      real(DP),                   intent(inout) :: heat                !! Accumulated tidal dissipation
      ! Internals
      real(DP), dimension(NDIM)                 :: r

      if (param%itide_model == TIDE_MODEL_CONSTANT_Q) then
         call swiftest_tides_constant_q_pair(param, source_mass, target_mass, source_Ip * source_mass * source_radius**2, &
                                             source_response * source_radius**5, dt, rsource, rtarget, vsource, vtarget, &
                                             spin, delta_spin_momentum, heat)
      else
         call swiftest_tides_time_lag_pair(rsource, rtarget, 1.0_DP / source_mass, 1.0_DP / target_mass, target_mass**2, &
                                           1.0_DP / (source_Ip * source_mass * source_radius**2), &
                                           6.0_DP * param%GU * source_response * source_radius**5, dt, &
                                           vsource, vtarget, spin, delta_spin_momentum, heat)
      end if

      return
   end subroutine swiftest_tides_pair


   pure module subroutine swiftest_tides_time_lag_pair(rsource, rtarget, inv_source_mass, inv_target_mass, &
                                                       target_mass2, inv_inertia, coefficient, dt, vsource, vtarget, &
                                                       spin, delta_spin_momentum, heat)
      !! author: David A. Minton
      !!
      !! Dissipative part of the Eggleton, Kiseleva & Hut equilibrium tide raised on the source body by the target body,
      !! with the time-lag normalization used by REBOUNDx tides_spin.
      !!
      !! At fixed positions the force is linear in the relative velocity and spin, so the implicit midpoint equation is
      !! solved separately along and across $\mathbf{r}$. The transverse impulse changes the spin of the source body.
      !! The masses and the moment of inertia come as reciprocals, which callers that apply many tides with the same
      !! bodies take once. The body of this routine is written once, in swiftest_tides_time_lag_pair.inc, which the
      !! small-system fast path of WHM includes too, so that it can be inlined there.
      !!
      !! References:
      !!   Eggleton, Kiseleva & Hut (1998), ApJ, 499, 853.
      !!   Lu et al. (2023), the REBOUNDx tides_spin effect.
      implicit none
      include "swiftest_tides_time_lag_pair.inc"

      return
   end subroutine swiftest_tides_time_lag_pair


   subroutine swiftest_tides_constant_q_pair(param, source_mass, target_mass, inertia, response, dt, rsource, rtarget, &
                                             vsource, vtarget, spin, delta_spin_momentum, heat)
      !! author: David A. Minton
      !!
      !! Orbit-averaged quadrupole tide raised on the source body by the target body.
      !!
      !! Integrate the specific orbital angular momentum and the eccentricity, and determine the semimajor axis from those
      !! two quantities, so that the spin and the orbit exchange exactly the same angular momentum at finite eccentricity.
      !! The orbital plane, apsidal direction and true anomaly are preserved.
      !!
      !! References:
      !!   Cheng, Lee & Peale (2014), Icarus, doi:10.1016/j.icarus.2014.01.046, eqs. (15)-(17).
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in)    :: param               !! Current run configuration parameters
      real(DP),                   intent(in)    :: source_mass         !! Mass of the body the tide is raised on
      real(DP),                   intent(in)    :: target_mass         !! Mass of the body that raises the tide
      real(DP),                   intent(in)    :: inertia             !! Polar moment of inertia of the source, $C$
      real(DP),                   intent(in)    :: response            !! $k_2 R^5 / Q$ of the source
      real(DP),                   intent(in)    :: dt                  !! Time over which the tide acts
      real(DP), dimension(NDIM),  intent(inout) :: rsource             !! Position of the source
      real(DP), dimension(NDIM),  intent(inout) :: rtarget             !! Position of the target
      real(DP), dimension(NDIM),  intent(inout) :: vsource             !! Velocity of the source
      real(DP), dimension(NDIM),  intent(inout) :: vtarget             !! Velocity of the target
      real(DP), dimension(NDIM),  intent(inout) :: spin                !! Spin vector of the source (rad / TU)
      real(DP), dimension(NDIM),  intent(inout) :: delta_spin_momentum !! Accumulated spin angular momentum change
      real(DP),                   intent(inout) :: heat                !! Accumulated tidal dissipation
      ! Internals
      real(DP), dimension(NDIM)                 :: r, v, axis, radial, transverse, dhvec, dspin, dr, dv
      real(DP)                                  :: total_mass, reduced_mass, mu, strength, rn, vr, h, omega, e_mid
      real(DP)                                  :: ecosf, esinf, e, hdot, dlog_e, dh, hf, ef, rf, rho_change
      real(DP)                                  :: orbital_work

      r(:) = rtarget(:) - rsource(:)
      rn = sqrt(dot_product(r, r))
      if (rn <= 0.0_DP) return
      v(:) = vtarget(:) - vsource(:)
      total_mass = source_mass + target_mass
      reduced_mass = source_mass * (target_mass / total_mass)
      mu = param%GU * total_mass
      if (dot_product(v, v) >= 2.0_DP * mu / rn) return
      ! The cross products are written out, so that they stay inline
      axis(1) = r(2) * v(3) - r(3) * v(2)
      axis(2) = r(3) * v(1) - r(1) * v(3)
      axis(3) = r(1) * v(2) - r(2) * v(1)
      h = sqrt(dot_product(axis, axis))
      if (h <= 0.0_DP) return
      axis(:) = axis(:) / h
      radial(:) = r(:) / rn
      transverse(1) = axis(2) * radial(3) - axis(3) * radial(2)
      transverse(2) = axis(3) * radial(1) - axis(1) * radial(3)
      transverse(3) = axis(1) * radial(2) - axis(2) * radial(1)
      vr = dot_product(v, radial)
      ecosf = h * h / (mu * rn) - 1.0_DP
      esinf = vr * h / mu
      e = sqrt(dot_product([ecosf, esinf], [ecosf, esinf]))
      if (e >= 0.36_DP) then
         write(*, '(A,F8.4)') "CONSTANT_Q requires bound orbits with eccentricity below 0.36. Eccentricity = ", e
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if

      strength = 1.5_DP * param%GU * target_mass**2 * response
      omega = dot_product(spin, axis)
      call swiftest_tides_constant_q_rates(mu, reduced_mass, strength, h, e, omega, hdot, dlog_e)
      dh = 0.5_DP * dt * hdot
      e_mid = 1.0_DP + 0.5_DP * dt * dlog_e
      if ((abs(dh) >= h) .or. (e_mid <= 0.0_DP) .or. (e * e_mid >= 1.0_DP)) then
         write(*, '(A)') "CONSTANT_Q tidal evolution is too fast for this step. Reduce DT."
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if
      call swiftest_tides_constant_q_rates(mu, reduced_mass, strength, h + dh, e * e_mid, &
                                           omega - reduced_mass * dh / inertia, hdot, dlog_e)

      dh = dt * hdot
      hf = dh / h
      ef = dt * dlog_e * e_mid
      if ((abs(hf) >= 1.0_DP) .or. (abs(ef) >= 1.0_DP)) then
         write(*, '(A)') "CONSTANT_Q tidal evolution is too fast for this step. Reduce DT."
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if

      ! Use increments in radius and velocity to avoid an element-to-state round trip
      rho_change = ef * ecosf / (1.0_DP + ecosf)
      rf = (hf * (2.0_DP + hf) - rho_change) / (1.0_DP + rho_change)
      dr(:) = rf * r(:)
      dv(:) = (vr * (ef - hf) / (1.0_DP + hf)) * radial(:) + ((h / rn) * (hf - rf) / (1.0_DP + rf)) * transverse(:)
      rsource(:) = rsource(:) - (target_mass / total_mass) * dr(:)
      rtarget(:) = rtarget(:) + (source_mass / total_mass) * dr(:)
      vsource(:) = vsource(:) - (target_mass / total_mass) * dv(:)
      vtarget(:) = vtarget(:) + (source_mass / total_mass) * dv(:)

      dhvec(:) = -reduced_mass * dh * axis(:)
      dspin(:) = dhvec(:) / inertia
      ! E_orbit = reduced_mass * mu**2 * (e**2 - 1) / (2 * h**2)
      orbital_work = 0.5_DP * reduced_mass * (mu / (h + dh))**2 &
                     * (e * e * ef * (2.0_DP + ef) + (1.0_DP - e * e) * hf * (2.0_DP + hf))
      heat = heat - orbital_work - dot_product(dhvec, spin + 0.5_DP * dspin)
      spin(:) = spin(:) + dspin(:)
      delta_spin_momentum(:) = delta_spin_momentum(:) + dhvec(:)

      return
   end subroutine swiftest_tides_constant_q_pair


   pure subroutine swiftest_tides_constant_q_rates(mu, reduced_mass, strength, h, e, omega, hdot, dlog_e)
      !! author: David A. Minton
      !!
      !! Rates of change of the specific orbital angular momentum and of $\ln e$ from the $O(e^2)$ harmonics, which change
      !! sign at the 1:2, 1:1 and 3:2 spin-orbit commensurabilities.
      !!
      !! References:
      !!   Cheng, Lee & Peale (2014), Icarus, doi:10.1016/j.icarus.2014.01.046, Table 2 (coefficients D and E).
      implicit none
      ! Arguments
      real(DP), intent(in)  :: mu           !! Gravitational parameter of the pair, $G(m_1 + m_2)$
      real(DP), intent(in)  :: reduced_mass !! Reduced mass of the pair
      real(DP), intent(in)  :: strength     !! $\frac{3}{2} G m_2^2 k_2 R^5 / Q$ of the source
      real(DP), intent(in)  :: h            !! Specific orbital angular momentum
      real(DP), intent(in)  :: e            !! Eccentricity
      real(DP), intent(in)  :: omega        !! Spin rate of the source projected on the orbit normal
      real(DP), intent(out) :: hdot         !! Rate of change of `h`
      real(DP), intent(out) :: dlog_e       !! Rate of change of $\ln e$
      ! Internals
      real(DP)              :: a, n, torque_scale, s_half, s_sync, s_threehalves, spin_coefficient, orbit_coefficient

      a = h * h / (mu * (1.0_DP - e * e))
      n = sqrt(mu / a) / a
      torque_scale = strength / a**6
      s_half = swiftest_tides_phase_sign(omega / n - 0.5_DP)
      s_sync = swiftest_tides_phase_sign(omega / n - 1.0_DP)
      s_threehalves = swiftest_tides_phase_sign(omega / n - 1.5_DP)

      spin_coefficient = -5.0_DP * s_sync + 12.25_DP * s_threehalves + 0.25_DP * s_half
      orbit_coefficient = -5.0_DP * s_sync + 18.375_DP * s_threehalves + 0.125_DP * s_half - 0.75_DP
      hdot = (torque_scale / reduced_mass) * (s_sync + e * e * spin_coefficient)
      dlog_e = (torque_scale / (reduced_mass * n * a * a)) * (orbit_coefficient - spin_coefficient - 0.5_DP * s_sync)

      return
   end subroutine swiftest_tides_constant_q_rates


   pure function swiftest_tides_phase_sign(detuning) result(phase_sign)
      !! author: David A. Minton
      !!
      !! Sign of the phase lag of one tidal harmonic, smoothed only within one percent of the orbital mean motion on either
      !! side of the commensurability.
      implicit none
      ! Arguments
      real(DP), intent(in) :: detuning   !! Spin-orbit frequency offset from the commensurability, in units of $n$
      ! Result
      real(DP)             :: phase_sign !! Smoothed sign of the phase lag
      ! Internals
      real(DP)             :: x

      x = max(-1.0_DP, min(1.0_DP, detuning / 0.01_DP))
      phase_sign = 0.5_DP * x * (3.0_DP - x * x)

      return
   end function swiftest_tides_phase_sign

end submodule s_swiftest_tides
