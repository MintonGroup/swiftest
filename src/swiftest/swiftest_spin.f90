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
      !! Read a run's torque tables once. The tabulated values are angular accelerations at
      !! 2.5 au, radius 1 km, and bulk density 2500 kg/m^3, as in the Brož benchmarks.
      integer :: unit, ierr, ntables, n, i, j
      real(DP) :: left, right
      character(STRMAX) :: line

      open(newunit=unit, file=param%yorp_file, status="old", action="read", iostat=ierr)
      if (ierr /= 0) then
         write(*,'(A)') "Cannot open YORP_FILE " // trim(param%yorp_file)
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if
      read(unit, '(A)', iostat=ierr) line
      if (ierr /= 0) goto 900
      ntables = 0
      read(line, *, iostat=ierr) ntables
      if (ierr /= 0) goto 900
      if (ntables < 1) goto 900
      allocate(param%yorp_tables(ntables))

      do i = 1, ntables
         associate(table => param%yorp_tables(i))
            table%name = ""
            table%efficiency = -1.0_DP
            n = 0
            read(unit, '(A)', iostat=ierr) line
            if (ierr /= 0) goto 900
            read(line, *, iostat=ierr) table%name, table%efficiency, n
            if (ierr /= 0) goto 900
            if (len_trim(table%name) == 0 .or. n < 2) goto 900
            if (any(param%yorp_tables(:i-1)%name == table%name)) goto 900
            if (.not. ieee_is_finite(table%efficiency)) goto 900
            if (table%efficiency < 0.0_DP) goto 900
            allocate(table%tilt(n), table%rate(2,n), table%slope(2,n))
            do j = 1, n
               read(unit, '(A)', iostat=ierr) line
               if (ierr /= 0) goto 900
               ! Initialize to sentinel values so a null field cannot leave an undefined value.
               table%tilt(j) = -1.0_DP
               table%rate(:,j) = huge(1.0_DP)
               read(line, *, iostat=ierr) table%tilt(j), table%rate(:,j)
               if (ierr /= 0) goto 900
               if (.not. all(ieee_is_finite([table%tilt(j), table%rate(:,j)]))) goto 900
               if (any(table%rate(:,j) == huge(1.0_DP))) goto 900
            end do
            if (table%tilt(1) /= 0.0_DP .or. table%tilt(n) /= 180.0_DP) goto 900
            if (any(table%tilt(2:) <= table%tilt(:n-1))) goto 900

            table%tilt = table%tilt * DEG2RAD
            ! At the poles there is no preferred tilt direction.
            table%rate(2,1) = 0.0_DP
            table%rate(2,n) = 0.0_DP
            table%slope(:,1) = (table%rate(:,2) - table%rate(:,1)) / (table%tilt(2) - table%tilt(1))
            do j = 2, n-1
               left = table%tilt(j) - table%tilt(j-1)
               right = table%tilt(j+1) - table%tilt(j)
               table%slope(:,j) = (right * (table%rate(:,j) - table%rate(:,j-1)) / left + &
                                   left * (table%rate(:,j+1) - table%rate(:,j)) / right) / (left + right)
            end do
            table%slope(:,n) = (table%rate(:,n) - table%rate(:,n-1)) / (table%tilt(n) - table%tilt(n-1))
         end associate
      end do
      close(unit)
      return

900   close(unit)
      write(*,'(A)') "Invalid YORP table in " // trim(param%yorp_file)
      call base_util_exit(FAILURE, param%display_unit)
   end procedure swiftest_spin_read_yorp

   pure function yorp_rate(table, tilt) result(rate)
      !! Cubic Hermite interpolation of the axial and tilt torques.
      type(swiftest_yorp_table), intent(in) :: table
      real(DP), intent(in) :: tilt
      real(DP) :: rate(2), u, width
      integer :: j

      do j = 1, size(table%tilt)-2
         if (tilt <= table%tilt(j+1)) exit
      end do
      width = table%tilt(j+1) - table%tilt(j)
      u = (tilt - table%tilt(j)) / width
      rate = (1-u)**2 * ((1+2*u)*table%rate(:,j) + u*width*table%slope(:,j)) + &
             u**2 * ((3-2*u)*table%rate(:,j+1) + (u-1)*width*table%slope(:,j+1))
   end function yorp_rate

   function spin_precess(spin, normal, coefficient, dt) result(updated)
      !! Exact precession about a fixed normal at constant spin speed.
      real(DP), intent(in) :: spin(NDIM), normal(NDIM), coefficient, dt
      real(DP) :: updated(NDIM), omega, phase, transverse(NDIM)

      updated = spin
      omega = norm2(spin)
      if (omega <= tiny(omega) .or. coefficient == 0.0_DP) return
      phase = -coefficient * dot_product(spin/omega, normal) * dt / omega
      transverse = spin - dot_product(spin, normal)*normal
      updated = spin + (cos(phase)-1.0_DP)*transverse + sin(phase)*(normal .cross. transverse)
      updated = updated * (omega/norm2(updated))
   end function spin_precess

   module procedure swiftest_spin_finish_pending
      !! Synchronize the spin at an endpoint before saving it or changing the bodies.
      real(DP) :: dt

      dt = self%pending_spin_dt
      if (dt == 0.0_DP) return
      self%pending_spin_dt = 0.0_DP
      call swiftest_spin_step_system(self, param, dt)
   end procedure swiftest_spin_finish_pending

   module procedure swiftest_spin_validate_tides
      !! A nonzero dissipation parameter opts a body into the selected equilibrium tide.
      integer(I4B) :: i
      logical :: enabled, constant_q
      real(DP) :: central_dissipation, dissipation(self%pl%nbody)
      character(STRMAX) :: parameter_name

      constant_q = param%tide_model == "CONSTANT_Q"
      associate(cb => self%cb, pl => self%pl)
         if (constant_q) then
            parameter_name = "Q"
            central_dissipation = cb%Q
            if (pl%nbody > 0) dissipation = pl%Q(:pl%nbody)
         else
            parameter_name = "tidal_time_lag"
            central_dissipation = cb%tlag
            if (pl%nbody > 0) dissipation = pl%tlag(:pl%nbody)
         end if
         if (.not. ieee_is_finite(central_dissipation) .or. .not. all(ieee_is_finite(dissipation))) then
            write(*,'(A)') trim(parameter_name) // " must be finite."
            call base_util_exit(FAILURE, param%display_unit)
            return
         end if
         enabled = central_dissipation /= 0.0_DP .or. any(dissipation /= 0.0_DP)
         if (.not. enabled) return
         if (param%integrator /= INT_WHM .or. .not. param%lclose) then
            write(*,'(A)') "N-body tidal dissipation requires WHM and CHK_CLOSE."
            call base_util_exit(FAILURE, param%display_unit)
            return
         end if

         call validate_body(cb%info%name, central_dissipation, cb%k2, cb%mass, cb%radius, cb%Ip(3), cb%rot)
         do i = 1, pl%nbody
            call validate_body(pl%info(i)%name, dissipation(i), pl%k2(i), pl%mass(i), pl%radius(i), pl%Ip(3,i), pl%rot(:,i))
         end do
      end associate

   contains

      subroutine validate_body(name, dissipation, love, mass, radius, inertia, spin)
         character(len=*), intent(in) :: name
         real(DP), intent(in) :: dissipation, love, mass, radius, inertia, spin(NDIM)

         if (dissipation == 0.0_DP) return
         if (all(ieee_is_finite([love, mass, radius, inertia, spin]))) then
            if (min(dissipation, love, mass, radius, inertia) > 0.0_DP) return
         end if
         write(*,'(A)') trim(name) // ": tides require positive " // trim(parameter_name) // &
                        ", k2, mass, radius and Ip(3), and a finite spin."
         call base_util_exit(FAILURE, param%display_unit)
      end subroutine validate_body
   end procedure swiftest_spin_validate_tides


   module procedure swiftest_spin_step_system
      !! Advance the orbit-averaged spin at one endpoint of the outer orbital step.
      !! The orbit and its harmonics determine the forcing through the heliocentric state.
      real(DP), parameter :: au_m = 149597870700.0_DP
      real(DP) :: r(NDIM), h(NDIM), normal(NDIM), spin(NDIM), old_spin(NDIM), transverse(NDIM)
      real(DP) :: mu, a_inv, a_eta, rn, hn, omega, tilt, shape, coefficient, inertia, density, radius_m
      real(DP) :: rate(2), scale, tilt_mid, omega_mid, omega_new, tilt_new, dE, precession_dt
      integer :: i, j, id_yorp, id_prec

      id_prec = 0
      id_yorp = 0
      if (param%lenergy) then
         id_prec = self%get_ledger_id("spin_precession")
         if (param%lyorp) id_yorp = self%get_ledger_id("yorp")
      end if

      associate(pl => self%pl)
         do i = 1, pl%nbody
            if (pl%status(i) /= ACTIVE .or. pl%ldiscard(i)) cycle
            shape = 0.0_DP
            if (all(ieee_is_finite(pl%Ip(:,i)))) then
               if (pl%Ip(3,i) > 0.0_DP) shape = 1.0_DP - 0.5_DP * sum(pl%Ip(:2,i)) / pl%Ip(3,i)
            end if
            if (shape == 0.0_DP .and. .not. param%lyorp) cycle
            spin = pl%rot(:,i) * DEG2RAD
            if (.not. all(ieee_is_finite(spin))) cycle
            omega = norm2(spin)
            if (omega <= tiny(omega)) cycle
            r = pl%rh(:,i)
            rn = norm2(r)
            mu = self%cb%Gmass + pl%Gmass(i)
            if (rn <= 0.0_DP .or. mu <= 0.0_DP) cycle
            a_inv = 2.0_DP/rn - dot_product(pl%vh(:,i), pl%vh(:,i))/mu
            if (a_inv <= 0.0_DP) cycle
            h = r .cross. pl%vh(:,i)
            hn = norm2(h)
            if (hn <= 0.0_DP) cycle
            normal = h / hn
            inertia = 0.0_DP
            if (allocated(pl%radius)) inertia = pl%Ip(3,i) * pl%mass(i) * pl%radius(i)**2
            if (.not. ieee_is_finite(inertia)) inertia = 0.0_DP

            coefficient = 0.0_DP
            if (shape /= 0.0_DP) then
               ! a_eta = a sqrt(1-e^2), obtained without subtracting e^2 from 1.
               a_eta = hn / sqrt(mu*a_inv)
               coefficient = 1.5_DP * self%cb%Gmass / a_eta**3 * shape
            end if

            precession_dt = dt
            if (param%lyorp) precession_dt = 0.5_DP * dt
            if (coefficient /= 0.0_DP) then
               old_spin = spin
               spin = spin_precess(spin, normal, coefficient, precession_dt)
               if (id_prec > 0) call self%book_ledger(id_prec, dL=inertia*(spin-old_spin))
               pl%rot(:,i) = spin * RAD2DEG
            end if

            if (.not. param%lyorp) cycle
            apply_yorp: block
               if (inertia <= 0.0_DP .or. pl%radius(i) <= 0.0_DP .or. pl%mass(i) <= 0.0_DP) exit apply_yorp
               do j = 1, size(param%yorp_tables)
                  if (param%yorp_tables(j)%name == pl%info(i)%name) exit
               end do
               if (j > size(param%yorp_tables)) exit apply_yorp

               associate(table => param%yorp_tables(j))
                  radius_m = pl%radius(i) * param%DU2M
                  density = pl%mass(i) * param%MU2KG / ((4.0_DP/3.0_DP)*PI*radius_m**3)
                  scale = table%efficiency * (2.5_DP*au_m*a_inv/param%DU2M)**2 * &
                          (1000.0_DP/radius_m)**2 * (2500.0_DP/density) * param%TU2S**2
                  if (scale == 0.0_DP) exit apply_yorp
                  old_spin = spin
                  spin = spin / omega
                  transverse = spin - dot_product(spin, normal)*normal
                  tilt = atan2(norm2(normal .cross. spin), dot_product(spin, normal))
                  rate = scale * yorp_rate(table, tilt)
                  ! Integrate angular speed and tilt with the explicit midpoint rule at a fixed orbit.
                  omega_mid = omega + 0.5_DP*dt*rate(1)
                  if (omega_mid <= 0.0_DP) then
                     spin = 0.0_DP
                  else
                     tilt_mid = max(0.0_DP, min(PI, tilt + 0.5_DP*dt*rate(2)/omega))
                     rate = scale * yorp_rate(table, tilt_mid)
                     omega_new = max(0.0_DP, omega + dt*rate(1))
                     if (norm2(transverse) > 16*epsilon(1.0_DP)) then
                        tilt_new = max(0.0_DP, min(PI, tilt + dt*rate(2)/omega_mid))
                        spin = cos(tilt_new)*normal + sin(tilt_new)*(transverse/norm2(transverse))
                     end if
                     spin = omega_new*spin
                  end if
                  pl%rot(:,i) = spin * RAD2DEG
                  if (id_yorp > 0) then
                     dE = 0.5_DP * inertia * dot_product(spin-old_spin, spin+old_spin)
                     call self%book_ledger(id_yorp, dE=dE, dL=inertia*(spin-old_spin))
                  end if
               end associate
            end block apply_yorp
            if (coefficient /= 0.0_DP) then
               old_spin = pl%rot(:,i) * DEG2RAD
               spin = spin_precess(old_spin, normal, coefficient, precession_dt)
               if (id_prec > 0) call self%book_ledger(id_prec, dL=inertia*(spin-old_spin))
               pl%rot(:,i) = spin * RAD2DEG
            end if
         end do
      end associate
   end procedure swiftest_spin_step_system

end submodule s_swiftest_spin
