! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(helio) s_helio_kick
   use swiftest
contains

   module subroutine helio_kick_getacch_pl(self, nbody_system, param, t, lbeg)
      !! author: David A. Minton
      !!
      !! Compute heliocentric accelerations of massive bodies
      !!
      !! Adapted from David E. Kaufmann's Swifter routine helio_kick_getacch.f90
      !! Adapted from Hal Levison's Swift routine helio_kick_getacch.f
      implicit none
      ! Arguments
      class(helio_pl),              intent(inout) :: self   
         !! Helio massive body particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t      
         !! Current simulation time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step

      ! Which rotation phase of the central body the kick uses (see shgrav_acc)
      nbody_system%lbeg = lbeg

      if (self%nbody == 0) then
         if (param%lnon_spherical_cb) then
            nbody_system%cb%aobl = 0.0_DP
            if (lbeg) then
               nbody_system%cb%aoblbeg = 0.0_DP
            else
               nbody_system%cb%aoblend = 0.0_DP
            end if
         end if
         return
      end if

      associate(cb => nbody_system%cb, pl => self, npl => self%nbody)
         call pl%accel_int(param)
         if (param%lnon_spherical_cb) then 
            ! Barycentric velocity kicks: no central body reflex term (see swiftest_non_spherical_cb_acc_pl)
            call pl%accel_non_spherical_cb(nbody_system, lreflex=.false.)
            if (lbeg) then
               cb%aoblbeg = cb%aobl
            else
               cb%aoblend = cb%aobl
            end if
         end if
         if (param%lgr) call pl%accel_gr(param)
         ! Non-gravitational forces are computed on their own and recorded, so that the kick can book the work they do 
         ! into the energy ledger (see swiftest_util_book_ledger_kick_system)
         if (param%lyarkovsky) then
            if (param%lenergy) call nbody_system%begin_ledger_accel(pl)
            call pl%accel_yarkovsky(nbody_system, param)
            if (param%lenergy) then
               if (nbody_system%ledger_id_yarkovsky == 0) &
                  nbody_system%ledger_id_yarkovsky = nbody_system%get_ledger_id("yarkovsky")
               call nbody_system%end_ledger_accel(pl, nbody_system%ledger_id_yarkovsky)
            end if
         end if
         if (param%lradiation) call pl%accel_radiation(nbody_system, param)
         if (param%lextra_force) then
            if (param%lenergy) call nbody_system%begin_ledger_accel(pl)
            call pl%accel_user(nbody_system, param, t, lbeg)
            if (param%lenergy) then
               if (nbody_system%ledger_id_user_force == 0) &
                  nbody_system%ledger_id_user_force = nbody_system%get_ledger_id("user_force")
               call nbody_system%end_ledger_accel(pl, nbody_system%ledger_id_user_force)
            end if
         end if
         if (param%lext_pert) call swiftest_ext_pert_accel_pl(nbody_system, param, t, lbary=.true.)
      end associate

      return
   end subroutine helio_kick_getacch_pl


   module subroutine helio_kick_getacch_tp(self, nbody_system, param, t, lbeg)
      !! author: David A. Minton
      !!
      !! Compute heliocentric accelerations of test particles
      !!
      !! Adapted from David E. Kaufmann's Swifter routine helio_kick_getacch_tp.f90
      !! Adapted from Hal Levison's Swift routine helio_kick_getacch_tp.f
      implicit none
      ! Arguments
      class(helio_tp),              intent(inout) :: self   
         !! Helio test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t      
         !! Current time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step
   
      if (self%nbody == 0) return

      associate(tp => self, cb => nbody_system%cb, pl => nbody_system%pl, npl => nbody_system%pl%nbody)
         nbody_system%lbeg = lbeg
         if (npl > 0) then
            if (nbody_system%lbeg) then
               call tp%accel_int(param, pl%Gmass(1:npl), pl%rbeg(:,1:npl), npl)
            else
               call tp%accel_int(param, pl%Gmass(1:npl), pl%rend(:,1:npl), npl)
            end if
         end if
         if (param%lnon_spherical_cb) call tp%accel_non_spherical_cb(nbody_system, lreflex=.false.)
         if (param%lgr) call tp%accel_gr(param)
         if (param%lextra_force) call tp%accel_user(nbody_system, param, t, lbeg)
         if (param%lext_pert) call swiftest_ext_pert_accel_tp(nbody_system, param, t, lbeg, lbary=.true.)
      end associate

      return
   end subroutine helio_kick_getacch_tp


   module subroutine helio_kick_vb_pl(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kick barycentric velocities of bodies
      !!
      !! Adapted from Martin Duncan and Hal Levison's Swift routine kickvh.f 
      !! Adapted from David E. Kaufmann's Swifter routine helio_kick_vb.f90
      implicit none
      ! Arguments
      class(helio_pl),              intent(inout) :: self   
         !! Swiftest generic body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t      
         !! Current time
      real(DP),                     intent(in)    :: dt     
         !! Stepsize
      logical,                      intent(in)    :: lbeg   
         !! Logical flag indicating whether this is the beginning of the half step or not. 
      ! Internals
      integer(I4B) :: i, npl

      if (self%nbody == 0) return

      associate(pl => self)
         npl = self%nbody
         do i = 1, npl  ! component by component: an array section assignment becomes one memset per body
            pl%ah(1, i) = 0.0_DP
            pl%ah(2, i) = 0.0_DP
            pl%ah(3, i) = 0.0_DP
         end do
         call pl%accel(nbody_system, param, t, lbeg)
         if (lbeg) then
            call pl%set_beg_end(rbeg = pl%rh)
         else
            call pl%set_beg_end(rend = pl%rh)
         end if
#ifdef DOCONLOC
         do concurrent(i = 1:npl) shared(pl, dt)
#else
         do concurrent(i = 1:npl) 
#endif
            if (pl%lmask(i)) then
               pl%vb(1, i) = pl%vb(1, i) + pl%ah(1, i) * dt
               pl%vb(2, i) = pl%vb(2, i) + pl%ah(2, i) * dt
               pl%vb(3, i) = pl%vb(3, i) + pl%ah(3, i) * dt
            end if
         end do
         ! The central body's spin takes the reaction to the torque of its non-spherical gravity on the bodies
         if (param%lnon_spherical_cb) call swiftest_obl_kick_cb_spin(nbody_system, param, dt)
         if (param%lenergy .and. allocated(nbody_system%ledger_accel)) then
            call nbody_system%book_ledger_kick(pl, pl%vb, dt, lbarycentric=.true.)
         end if
      end associate
   
      return
   end subroutine helio_kick_vb_pl


   module subroutine helio_kick_vb_tp(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kick barycentric velocities of bodies
      !!
      !! Adapted from Martin Duncan and Hal Levison's Swift routine kickvh_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine helio_kick_vb_tp.f90
      implicit none
      ! Arguments
      class(helio_tp),              intent(inout) :: self 
         !! Swiftest generic body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param 
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t     
         !! Current time
      real(DP),                     intent(in)    :: dt    
         !! Stepsize
      logical,                      intent(in)    :: lbeg  
         !! Logical flag indicating whether this is the beginning of the half step or not. 
      ! Internals
      integer(I4B) :: i, ntp

      if (self%nbody == 0) return

      associate(tp => self)
         ntp = self%nbody
         do i = 1, ntp  ! component by component: an array section assignment becomes one memset per body
            tp%ah(1, i) = 0.0_DP
            tp%ah(2, i) = 0.0_DP
            tp%ah(3, i) = 0.0_DP
         end do
         call tp%accel(nbody_system, param, t, lbeg)
#ifdef DOCONLOC
         do concurrent(i = 1:ntp) shared(tp, dt)
#else
         do concurrent(i = 1:ntp) 
#endif
            if (tp%lmask(i)) then
               tp%vb(:, i) = tp%vb(:, i) + tp%ah(:, i) * dt
            end if
         end do
      end associate
   
      return
   end subroutine helio_kick_vb_tp

   module subroutine helio_kick_yarkovsky_getacch_pl(self, nbody_system, param)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Calculate the Yarkovsky effect on massive bodies. 
      !! Based on Ferich, et al, 2022 (https://iopscience.iop.org/article/10.3847/1538-4365/ac8d60) and Veras, et al, 2015 (https://academic.oup.com/mnras/article/451/3/2814/1180328)
      implicit none

      ! Arguments
      class(helio_pl),           intent(inout) :: self
         !! helio massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i
      real(DP), dimension(NDIM) :: vbcb
      real(DP), dimension(:,:), allocatable :: vh

      ! The force depends on the body's position and motion relative to the Sun. Helio carries barycentric velocities, so
      ! subtract the Sun's barycentric velocity (as swiftest_util_coord_vb2vh_pl does, without changing the bodies' vh)
      associate(pl => self, cb => nbody_system%cb)
         vbcb(:) = 0.0_DP
         do i = pl%nbody, 1, -1
            if (pl%status(i) /= INACTIVE) vbcb(:) = vbcb(:) - pl%Gmass(i) * pl%vb(:, i) / cb%Gmass
         end do
         allocate(vh(NDIM, pl%nbody))
         do i = 1, pl%nbody
            vh(:, i) = pl%vb(:, i) - vbcb(:)
         end do
         call swiftest_yarkovsky_getacch_pl_all(pl%nbody, pl%lmask(:), pl%mu(:), pl%mass(:), pl%radius(:), pl%rh(:, :), &
            vh(:, :), pl%ah(:, :), pl%rot(:, :), pl%emissivity(:), pl%gamma(:), pl%albedo(:), &
            pl%rot_k(:), param%L_SUN_sys, param%inv_c2, param%sigma_sys, param%yark_radius_threshold_sys, &
            param%iyarkovsky_model, param%yark_rho_cp_sys)
      end associate
      
      return
   end subroutine helio_kick_yarkovsky_getacch_pl

end submodule s_helio_kick