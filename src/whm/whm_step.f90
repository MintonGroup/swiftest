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
      real(DP), dimension(0:self%pl%nbody) :: mass, radius, inertia, response
      real(DP), dimension(NDIM,0:self%pl%nbody) :: position, velocity
      logical, dimension(0:self%pl%nbody) :: interact

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         if (npl == 0) return
         if (cb%tlag == 0.0_DP .and. all(pl%tlag(:npl) == 0.0_DP)) return

         mass(0) = cb%mass
         mass(1:) = pl%mass(:npl)
         radius(0) = cb%radius
         radius(1:) = pl%radius(:npl)
         inertia(0) = cb%Ip(3)
         inertia(1:) = pl%Ip(3,:npl)
         response(0) = cb%k2 * cb%tlag
         response(1:) = pl%k2(:npl) * pl%tlag(:npl)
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
               r = position(:,j) - position(:,i)
               call whm_step_tidal_pair(r, mass(i), mass(j), inertia(i) * mass(i) * radius(i)**2, &
                                        6.0_DP * param%GU * response(i) * radius(i)**5, dt, &
                                        velocity(:,i), velocity(:,j), spin, delta_spin_momentum, heat)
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
         if (lbeg .and. (param%lgr .or. param%lyarkovsky)) pl%lfirst = .true.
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

end submodule s_whm_step
