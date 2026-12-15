! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(whm) s_whm_step
   use swiftest
contains

   module subroutine whm_step_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step massive bodies and and active test particles ahead in heliocentric coordinates
      !! 
      !! Adapted from Hal Levison's Swift routine step_kdk.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_step.f90
      implicit none
      ! Arguments
      class(whm_nbody_system),    intent(inout) :: self  
         !! WHM nbody system object
      class(swiftest_parameters), intent(inout) :: param 
         !! Current run configuration parameters 
      real(DP),                   intent(in)    :: t     
         !! Current simulation time
      real(DP),                   intent(in)    :: dt    
         !! Current stepsize

      associate(nbody_system => self, cb => self%cb, pl => self%pl, tp => self%tp)
         if (param%ltides) call whm_step_tides(self, param, 0.5_DP * dt, lbeg=.true.)
         tp%lfirst = pl%lfirst
         ! The kicks at the start of the step use the central body's rotation phase at t, and those at its end the phase at
         ! t + dt, so the phase at the end is computed first
         call cb%rotphase_update(param, dt)
         call pl%step(nbody_system, param, t, dt)
         call tp%step(nbody_system, param, t, dt)
         cb%rotphase = cb%rotphase_end
         if (param%ltides) call whm_step_tides(self, param, 0.5_DP * dt, lbeg=.false.)

      end associate
      return
   end subroutine whm_step_system 


   module subroutine whm_step_pl(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step planets ahead using kick-drift-kick algorithm
      !! 
      !! Adapted from Hal Levison's Swift routine step_kdk_pl.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_step_pl.f90
      implicit none
      ! Arguments
      class(whm_pl),                intent(inout) :: self   
         !! WHM massive body particle data structure
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody_system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t     
         !! Current simulation time
      real(DP),                     intent(in)    :: dt    
         !! Current stepsize
      ! Internals
      real(DP)                                    :: dth
      
      if (self%nbody == 0) then
         nbody_system%cb%aobl = 0.0_DP
         nbody_system%cb%aoblbeg = 0.0_DP
         nbody_system%cb%aoblend = 0.0_DP
         return
      end if

      associate(pl => self, cb => nbody_system%cb)
         dth = 0.5_DP * dt
         call pl%kick(nbody_system, param, t, dth,lbeg=.true.)
         call pl%vh2vj(cb) 
         if (param%lgr) call pl%gr_pos_kick(nbody_system, param, dth)
         call pl%drift(nbody_system, param, dt)
         if (param%lgr) call pl%gr_pos_kick(nbody_system, param, dth)
         call pl%j2h(cb)
         call pl%kick(nbody_system, param, t + dt, dth, lbeg=.false.)
      end associate

      return
   end subroutine whm_step_pl


   module subroutine whm_step_tp(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step active test particles ahead using kick-drift-kick algorithm
      !! 
      !! Adapted from Hal Levison's Swift routine step_kdk_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_step_tp.f90
      implicit none
      ! Arguments
      class(whm_tp),                intent(inout) :: self   
         !! WHM test particle data structure
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody_system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t     
         !! Current simulation time
      real(DP),                     intent(in)    :: dt    
         !! Current stepsize
      ! Internals
      real(DP)                                    :: dth

      if (self%nbody == 0) return

      select type(nbody_system)
      class is (whm_nbody_system)
         associate(tp => self, cb => nbody_system%cb, pl => nbody_system%pl)
            dth = 0.5_DP * dt
            call tp%kick(nbody_system, param, t, dth, lbeg=.true.)
            if (param%lgr) call tp%gr_pos_kick(nbody_system, param, dth)
            call tp%drift(nbody_system, param, dt)
            if (param%lgr) call tp%gr_pos_kick(nbody_system, param, dth)
            call tp%kick(nbody_system, param, t + dt, dth, lbeg=.false.)
         end associate
      end select

      return
   end subroutine whm_step_tp   

   subroutine whm_step_tides(self, param, dt, lbeg)
      !! Advance tides raised on each dissipating massive body by the other massive bodies.
      !! Reverse the order of these pair updates at the second endpoint of the WHM step.
      class(whm_nbody_system), intent(inout) :: self
      class(swiftest_parameters), intent(in) :: param
      real(DP), intent(in) :: dt
      logical, intent(in) :: lbeg
      integer(I4B) :: i, j, first, last, stride, npl
      real(DP) :: r(NDIM), spin(NDIM), delta_spin_momentum(NDIM), heat
      real(DP), dimension(0:self%pl%nbody) :: mass, radius, inertia, response, quality
      real(DP), dimension(NDIM,0:self%pl%nbody) :: position, velocity
      logical, dimension(0:self%pl%nbody) :: interact
      logical :: constant_q

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         if (npl == 0) return
         constant_q = param%tide_model == "CONSTANT_Q"
         if (constant_q) then
            if (cb%Q == 0.0_DP .and. all(pl%Q(:npl) == 0.0_DP)) return
            quality = [cb%Q, pl%Q(:npl)]
            response = [cb%k2, pl%k2(:npl)]
            where (quality > 0.0_DP)
               response = response / quality
            elsewhere
               response = 0.0_DP
            end where
         else
            if (cb%tlag == 0.0_DP .and. all(pl%tlag(:npl) == 0.0_DP)) return
            response(0) = cb%k2 * cb%tlag
            response(1:) = pl%k2(:npl) * pl%tlag(:npl)
         end if

         mass(0) = cb%mass
         mass(1:) = pl%mass(:npl)
         radius(0) = cb%radius
         radius(1:) = pl%radius(:npl)
         inertia(0) = cb%Ip(3)
         inertia(1:) = pl%Ip(3,:npl)
         position(:,0) = 0.0_DP
         position(:,1:) = pl%rh(:,:npl)
         velocity(:,0) = 0.0_DP
         velocity(:,1:) = pl%vh(:,:npl)
         interact(0) = .true.
         interact(1:) = pl%status(:npl) == ACTIVE .and. .not. pl%ldiscard(:npl) .and. mass(1:) > 0.0_DP
         first = merge(0, npl, lbeg)
         last = merge(npl, 0, lbeg)
         stride = merge(1, -1, lbeg)
         heat = 0.0_DP

         do i = first, last, stride
            if (.not. interact(i) .or. response(i) <= 0.0_DP) cycle
            if (i == 0) then
               spin = cb%rot * DEG2RAD
            else
               spin = pl%rot(:,i) * DEG2RAD
            end if
            delta_spin_momentum = 0.0_DP
            do j = first, last, stride
               if (i == j .or. .not. interact(j)) cycle
               if (constant_q) then
                  ! The orbit-averaged model uses the Kepler orbit about the central body.
                  if (i /= 0 .and. j /= 0) cycle
                  call whm_step_constant_q_pair(param, mass(i), mass(j), inertia(i) * mass(i) * radius(i)**2, &
                                                response(i) * radius(i)**5, dt, position(:,i), position(:,j), &
                                                velocity(:,i), velocity(:,j), spin, delta_spin_momentum, heat)
               else
                  r = position(:,j) - position(:,i)
                  call whm_step_tidal_pair(r, mass(i), mass(j), inertia(i) * mass(i) * radius(i)**2, &
                                           6.0_DP * param%GU * response(i) * radius(i)**5, dt, &
                                           velocity(:,i), velocity(:,j), spin, delta_spin_momentum, heat)
               end if
            end do
            if (i == 0) then
               cb%rot = spin * RAD2DEG
               cb%dL = cb%dL + delta_spin_momentum
            else
               pl%rot(:,i) = spin * RAD2DEG
            end if
         end do

         ! Restore the heliocentric frame after the central body took its share of the impulse.
         do i = 1, npl
            if (interact(i)) pl%vh(:,i) = velocity(:,i) - velocity(:,0)
         end do
         do i = 1, tp%nbody
            if (tp%status(i) == ACTIVE) tp%vh(:,i) = tp%vh(:,i) - velocity(:,0)
         end do
         if (constant_q) then
            do i = 1, npl
               if (interact(i)) pl%rh(:,i) = position(:,i) - position(:,0)
            end do
            do i = 1, tp%nbody
               if (tp%status(i) == ACTIVE) tp%rh(:,i) = tp%rh(:,i) - position(:,0)
            end do
            ! The cached Jacobi state and accelerations describe the old positions.
            pl%lfirst = .true.
         else if (lbeg .and. (param%lgr .or. param%lyarkovsky)) then
            pl%lfirst = .true.
         end if
         if (param%lenergy) call self%book_ledger(self%get_ledger_id("tides"), dE=-heat)
      end associate
   end subroutine whm_step_tides


   pure subroutine whm_step_tidal_pair(r, source_mass, target_mass, inertia, coefficient, dt, vsource, vtarget, spin, delta_spin_momentum, heat)
      !! Dissipative part of the Eggleton, Kiseleva & Hut equilibrium tide, with
      !! the time-lag normalization used by REBOUNDx tides_spin (Lu et al. 2023).
      real(DP), intent(in) :: r(NDIM), source_mass, target_mass, inertia, coefficient, dt
      real(DP), intent(inout) :: vsource(NDIM), vtarget(NDIM), spin(NDIM), delta_spin_momentum(NDIM), heat
      real(DP) :: r2, impulse_scale, mu_inv, normal(NDIM), slip(NDIM), radial(NDIM), transverse(NDIM), impulse(NDIM)
      real(DP) :: angular_impulse(NDIM)

      r2 = dot_product(r,r)
      if (r2 <= 0.0_DP) return
      normal = r / sqrt(r2)
      slip = vtarget - vsource - (spin .cross. r)
      radial = dot_product(slip,normal) * normal
      transverse = slip - radial
      impulse_scale = dt * coefficient * target_mass**2 / r2**4
      mu_inv = 1.0_DP/source_mass + 1.0_DP/target_mass

      ! At fixed positions the force is linear in the relative velocity and spin. Solve the implicit
      ! midpoint equation separately along and across r. The transverse impulse changes the source spin.
      radial = radial / (1.0_DP + 1.5_DP * impulse_scale * mu_inv)
      transverse = transverse / (1.0_DP + 0.5_DP * impulse_scale * (mu_inv + r2/inertia))
      impulse = -impulse_scale * (3.0_DP * radial + transverse)
      vtarget = vtarget + impulse/target_mass
      vsource = vsource - impulse/source_mass
      angular_impulse = -(r .cross. impulse)
      spin = spin + angular_impulse/inertia
      delta_spin_momentum = delta_spin_momentum + angular_impulse
      heat = heat + impulse_scale * (3.0_DP * dot_product(radial,radial) + dot_product(transverse,transverse))
   end subroutine whm_step_tidal_pair

   subroutine whm_step_constant_q_pair(param, source_mass, target_mass, inertia, response, dt, rsource, rtarget, &
                                       vsource, vtarget, spin, delta_spin_momentum, heat)
      !! Orbit-averaged quadrupole tide of Cheng, Lee & Peale (2014), Eqs. (15)-(17).
      !! Integrate specific orbital angular momentum and eccentricity. Determine the semimajor axis from those
      !! two quantities, so the spin and orbit exchange exactly the same angular momentum at finite eccentricity.
      class(swiftest_parameters), intent(in) :: param
      real(DP), intent(in) :: source_mass, target_mass, inertia, response, dt
      real(DP), intent(inout) :: rsource(NDIM), rtarget(NDIM), vsource(NDIM), vtarget(NDIM), spin(NDIM)
      real(DP), intent(inout) :: delta_spin_momentum(NDIM), heat
      real(DP) :: r(NDIM), v(NDIM), axis(NDIM), radial(NDIM), transverse(NDIM), dhvec(NDIM), dspin(NDIM)
      real(DP) :: total_mass, reduced_mass, mu, strength, rn, vr, h, omega, e_mid
      real(DP) :: ecosf, esinf, e, hdot, dlog_e, dh, hf, ef, rf, rho_change, orbital_work
      real(DP) :: dr(NDIM), dv(NDIM)

      r = rtarget - rsource
      rn = norm2(r)
      if (rn <= 0.0_DP) return
      v = vtarget - vsource
      total_mass = source_mass + target_mass
      reduced_mass = source_mass * (target_mass/total_mass)
      mu = param%GU * total_mass
      if (dot_product(v,v) >= 2.0_DP*mu/rn) return
      axis = r .cross. v
      h = norm2(axis)
      if (h <= 0.0_DP) return
      axis = axis / h
      radial = r / rn
      transverse = axis .cross. radial
      vr = dot_product(v, radial)
      ecosf = h*h/(mu*rn) - 1.0_DP
      esinf = vr*h/mu
      e = norm2([ecosf, esinf])
      if (e >= 0.36_DP) then
         write(*,'(A,F8.4)') "CONSTANT_Q requires bound orbits with eccentricity below 0.36. Eccentricity = ", e
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if

      strength = 1.5_DP * param%GU * target_mass**2 * response
      omega = dot_product(spin, axis)
      call constant_q_rates(mu, reduced_mass, strength, h, e, omega, hdot, dlog_e)
      dh = 0.5_DP * dt * hdot
      e_mid = 1.0_DP + 0.5_DP*dt*dlog_e
      if (abs(dh) >= h .or. e_mid <= 0.0_DP .or. e*e_mid >= 1.0_DP) then
         write(*,'(A)') "CONSTANT_Q tidal evolution is too fast for this step. Reduce DT."
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if
      call constant_q_rates(mu, reduced_mass, strength, h+dh, e*e_mid, &
                            omega-reduced_mass*dh/inertia, hdot, dlog_e)

      dh = dt * hdot
      hf = dh/h
      ef = dt*dlog_e*e_mid
      if (abs(hf) >= 1.0_DP .or. abs(ef) >= 1.0_DP) then
         write(*,'(A)') "CONSTANT_Q tidal evolution is too fast for this step. Reduce DT."
         call base_util_exit(FAILURE, param%display_unit)
         return
      end if

      ! Preserve the orbital plane, apsidal direction and true anomaly in the secular update.
      ! Use increments in radius and velocity to avoid an element-to-state round trip.
      rho_change = ef*ecosf/(1.0_DP+ecosf)
      rf = (hf*(2.0_DP+hf)-rho_change)/(1.0_DP+rho_change)
      dr = rf*r
      dv = (vr*(ef-hf)/(1.0_DP+hf))*radial + ((h/rn)*(hf-rf)/(1.0_DP+rf))*transverse
      rsource = rsource - (target_mass/total_mass)*dr
      rtarget = rtarget + (source_mass/total_mass)*dr
      vsource = vsource - (target_mass/total_mass)*dv
      vtarget = vtarget + (source_mass/total_mass)*dv

      dhvec = -reduced_mass*dh*axis
      dspin = dhvec/inertia
      ! E_orbit = reduced_mass * mu**2 * (e**2 - 1) / (2*h**2).
      orbital_work = 0.5_DP*reduced_mass*(mu/(h+dh))**2 * &
                     (e*e*ef*(2.0_DP+ef) + (1.0_DP-e*e)*hf*(2.0_DP+hf))
      heat = heat - orbital_work - dot_product(dhvec, spin+0.5_DP*dspin)
      spin = spin + dspin
      delta_spin_momentum = delta_spin_momentum + dhvec
   end subroutine whm_step_constant_q_pair


   pure subroutine constant_q_rates(mu, reduced_mass, strength, h, e, omega, hdot, dlog_e)
      !! The O(e**2) harmonics that change sign at the 1:2, 1:1 and 3:2 spin-orbit commensurabilities.
      real(DP), intent(in) :: mu, reduced_mass, strength, h, e, omega
      real(DP), intent(out) :: hdot, dlog_e
      real(DP) :: a, n, torque_scale, s_half, s_sync, s_threehalves, spin_coefficient, orbit_coefficient

      a = h*h/(mu*(1.0_DP-e*e))
      n = sqrt(mu/a)/a
      torque_scale = strength/a**6
      s_half = constant_q_phase_sign(omega/n - 0.5_DP)
      s_sync = constant_q_phase_sign(omega/n - 1.0_DP)
      s_threehalves = constant_q_phase_sign(omega/n - 1.5_DP)

      ! D and E in Table 2 of Cheng et al. expressed in terms of the three phase signs.
      spin_coefficient = -5.0_DP*s_sync + 12.25_DP*s_threehalves + 0.25_DP*s_half
      orbit_coefficient = -5.0_DP*s_sync + 18.375_DP*s_threehalves + 0.125_DP*s_half - 0.75_DP
      hdot = (torque_scale/reduced_mass) * (s_sync + e*e*spin_coefficient)
      dlog_e = (torque_scale/(reduced_mass*n*a*a)) * (orbit_coefficient - spin_coefficient - 0.5_DP*s_sync)
   end subroutine constant_q_rates


   pure real(DP) function constant_q_phase_sign(detuning) result(phase_sign)
      !! Smooth the sign only within one percent of the orbital mean motion around each commensurability.
      real(DP), intent(in) :: detuning
      real(DP) :: x
      x = max(-1.0_DP, min(1.0_DP, detuning/0.01_DP))
      phase_sign = 0.5_DP*x*(3.0_DP-x*x)
   end function constant_q_phase_sign

end submodule s_whm_step
