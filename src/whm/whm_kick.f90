! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(whm) s_whm_kick
   use swiftest
contains

   module subroutine whm_kick_getacch_pl(self, nbody_system, param, t, lbeg)
      !! author: David A. Minton
      !!
      !! Compute heliocentric accelerations of planets
      !!
      !! Adapted from Hal Levison's Swift routine getacch.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch.f90
      implicit none
      ! Arguments
      class(whm_pl),                intent(inout) :: self   
         !! WHM massive body particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest central body particle data structure
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t       
         !! Current time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step
      ! Internals
      integer(I4B)                                :: i
      real(DP), dimension(NDIM)                   :: ah0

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
         call pl%set_ir3()

         ah0(:) = whm_kick_getacch_ah0(pl%Gmass(2:npl), pl%rh(:,2:npl), npl-1)
         do i = 1, npl
            pl%ah(:, i) = pl%ah(:, i) + ah0(:)
         end do

         call whm_kick_getacch_ah1(cb, pl) 
         call whm_kick_getacch_ah2(cb, pl) 
         call pl%accel_int(param) 

         if (param%lnon_spherical_cb) then
            call pl%accel_non_spherical_cb(nbody_system)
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
         if (param%lext_pert) call swiftest_ext_pert_accel_pl(nbody_system, param, t, lbary=.false.)
      end associate

      return
   end subroutine whm_kick_getacch_pl


   module subroutine whm_kick_getacch_tp(self, nbody_system, param, t, lbeg)
      !! author: David A. Minton
      !!
      !! Compute heliocentric accelerations of test particles
      !!
      !! Adapted from Hal Levison's Swift routine getacch_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_tp.f90
      implicit none
      ! Arguments
      class(whm_tp),                intent(inout) :: self   
         !! WHM test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest central body particle data structure
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t      
         !! Current time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step
      ! Internals
      integer(I4B)                                :: i, npl, ntp
      real(DP), dimension(NDIM)                   :: ah0
   
      associate(tp => self, pl => nbody_system%pl, cb => nbody_system%cb)
         npl = nbody_system%pl%nbody
         ntp = self%nbody
         if (ntp == 0) return
         nbody_system%lbeg = lbeg

         if(npl > 0) then
            if (lbeg) then
               ah0(:) = whm_kick_getacch_ah0(pl%Gmass(1:npl), pl%rbeg(:, 1:npl), npl)
#ifdef DOCONLOC
               do concurrent(i = 1:ntp) shared(tp, ah0)
#else
               do concurrent(i = 1:ntp)
#endif
                  if (tp%lmask(i)) then
                     tp%ah(:, i) = tp%ah(:, i) + ah0(:)
                  end if
               end do
               call tp%accel_int(param, pl%Gmass(1:npl), pl%rbeg(:, 1:npl), npl)
            else
               ah0(:) = whm_kick_getacch_ah0(pl%Gmass(1:npl), pl%rend(:, 1:npl), npl)
#ifdef DOCONLOC
               do concurrent(i = 1:ntp) shared(tp, ah0)
#else
               do concurrent(i = 1:ntp)
#endif
                  if (tp%lmask(i)) then
                     tp%ah(:, i) = tp%ah(:, i) + ah0(:)
                  end if
               end do
               call tp%accel_int(param, pl%Gmass(1:npl), pl%rend(:, 1:npl), npl)
            end if
         end if

         if (param%lnon_spherical_cb) call tp%accel_non_spherical_cb(nbody_system)
         if (param%lgr) call tp%accel_gr(param) 
         if (param%lextra_force) call tp%accel_user(nbody_system, param, t, lbeg)
         if (param%lext_pert) call swiftest_ext_pert_accel_tp(nbody_system, param, t, lbeg, lbary=.false.)
      end associate

      return
   end subroutine whm_kick_getacch_tp


   function whm_kick_getacch_ah0(mu, rhp, n) result(ah0)
      !! author: David A. Minton
      !!
      !! Compute zeroth term heliocentric accelerations of planets 
      implicit none
      ! Arguments
      real(DP), dimension(:),   intent(in)         :: mu
      real(DP), dimension(:,:), intent(in)         :: rhp
      integer(I4B),             intent(in)         :: n
      ! Result
      real(DP), dimension(NDIM)                    :: ah0
      ! Internals
      real(DP)                                     :: fac, r2, ir3h
      integer(I4B)                                 :: i

      ah0(:) = 0.0_DP
      do i = 1, n
         r2 = dot_product(rhp(:, i), rhp(:, i))
         ir3h = 1.0_DP / (r2 * sqrt(r2)) 
         fac = mu(i) * ir3h 
         ah0(:) = ah0(:) - fac * rhp(:, i)
      end do

      return
   end function whm_kick_getacch_ah0


   pure subroutine whm_kick_getacch_ah1(cb, pl)
      !! author: David A. Minton
      !!
      !! Compute first term heliocentric accelerations of planets
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah1.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah1.f90
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in)    :: cb 
         !! WHM central body object
      class(whm_pl),      intent(inout) :: pl 
         !! WHM massive body object
      ! Internals
      integer(I4B)                 :: i, npl
      real(DP), dimension(NDIM)    :: ah1h, ah1j

      npl = pl%nbody
#ifdef DOCONLOC
      do concurrent (i = 2:npl) shared(pl, cb) local(ah1j, ah1h)
#else
      do concurrent (i = 2:npl)
#endif
         if (pl%lmask(i)) then
            ah1j(:) = pl%xj(:, i) * pl%ir3j(i)
            ah1h(:) = pl%rh(:, i) * pl%ir3h(i)
            pl%ah(:, i) = pl%ah(:, i) + cb%Gmass * (ah1j(:) - ah1h(:))
         end if
      end do
   
      return
   end subroutine whm_kick_getacch_ah1


   pure subroutine whm_kick_getacch_ah2(cb, pl)
      !! author: David A. Minton
      !!
      !! Compute second term heliocentric accelerations of planets
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah2.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah2.f90
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in)    :: cb 
         !! Swiftest central body object
      class(whm_pl),      intent(inout) :: pl 
         !! WHM massive body object
      ! Internals
      integer(I4B)                 :: i, npl
      real(DP)                     :: etaj, fac
      real(DP), dimension(NDIM)    :: ah2, ah2o
   
      npl = pl%nbody
      ah2(:) = 0.0_DP
      ah2o(:) = 0.0_DP
      etaj = cb%Gmass
      ! etaj and ah2o carry over from one iteration to the next, so this loop must run in order (not DO CONCURRENT)
      do i = 2, npl
         if (.not. pl%lmask(i)) cycle
         etaj = etaj + pl%Gmass(i - 1)
         fac = pl%Gmass(i) * cb%Gmass * pl%ir3j(i) / etaj
         ah2(:) = ah2o(:) + fac * pl%xj(:, i)
         pl%ah(:,i) = pl%ah(:, i) + ah2(:)
         ah2o(:) = ah2(:)
      end do
   
      return
   end subroutine whm_kick_getacch_ah2


   module subroutine whm_kick_vh_pl(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kick heliocentric velocities of massive bodies
      !!
      !! Adapted from Martin Duncan and Hal Levison's Swift routine kickvh.f 
      !! Adapted from David E. Kaufmann's Swifter routine whm_kickvh.f90 
      implicit none
      ! Arguments
      class(whm_pl),                intent(inout) :: self  
         !! WHM massive body object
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

      associate(pl => self, cb => nbody_system%cb)
         npl = self%nbody
         if (npl == 0) return
         if (lbeg) then
            ! The accelerations at the end of a step are reused for the kick that starts the next one, unless the spin of the
            ! central body, which sets the axis of its non-spherical field, turned in between: then they are recomputed, so
            ! that a run restarted at any step is the same as one that was not
            if (pl%lfirst) call pl%h2j(cb)
            if (pl%lfirst .or. swiftest_obl_spin_turns(nbody_system, param)) then
               do i = 1, npl  ! component by component: an array section assignment becomes one memset per body
                  pl%ah(1, i) = 0.0_DP
                  pl%ah(2, i) = 0.0_DP
                  pl%ah(3, i) = 0.0_DP
               end do
               call pl%accel(nbody_system, param, t, lbeg)
               pl%lfirst = .false.
            end if
            call pl%set_beg_end(rbeg = pl%rh)
         else
            do i = 1, npl  ! component by component: an array section assignment becomes one memset per body
               pl%ah(1, i) = 0.0_DP
               pl%ah(2, i) = 0.0_DP
               pl%ah(3, i) = 0.0_DP
            end do
            call pl%accel(nbody_system, param, t, lbeg)
            call pl%set_beg_end(rend = pl%rh)
         end if
#ifdef DOCONLOC
         do concurrent(i = 1:npl) shared(pl, dt)
#else
         do concurrent(i = 1:npl)
#endif
            if (pl%lmask(i)) then
               pl%vh(:, i) = pl%vh(:, i) + pl%ah(:, i) * dt
            end if
         end do
         ! The central body's spin takes the reaction to the torque of its non-spherical gravity on the bodies (pl%aobl, from
         ! the accelerations of this kick)
         if (param%lnon_spherical_cb) call swiftest_obl_kick_cb_spin(nbody_system, param, dt)
         if (param%lenergy .and. allocated(nbody_system%ledger_accel)) then
            call nbody_system%book_ledger_kick(pl, pl%vh, dt, lbarycentric=.false.)
         end if
      end associate

      return
   end subroutine whm_kick_vh_pl


   module subroutine whm_kick_vh_tp(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kick heliocentric velocities of test particles
      !!
      !! Adapted from Martin Duncan and Hal Levison's Swift routine kickvh_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kickvh_tp.f90
      implicit none
      ! Arguments
      class(whm_tp),                intent(inout) :: self   
         !! WHM massive body object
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
         ! Recompute rather than reuse the accelerations at the start of a step if the central body's spin axis turns (see
         ! whm_kick_vh_pl)
         if (tp%lfirst .or. (lbeg .and. swiftest_obl_spin_turns(nbody_system, param))) then
#ifdef DOCONLOC
            do concurrent(i = 1:ntp) shared(tp)
#else
            do concurrent(i = 1:ntp)
#endif
               if (tp%lmask(i)) then
                  tp%ah(1, i) = 0.0_DP
                  tp%ah(2, i) = 0.0_DP
                  tp%ah(3, i) = 0.0_DP
               end if
            end do
            call tp%accel(nbody_system, param, t, lbeg=.true.)
            tp%lfirst = .false.
         end if
         if (.not.lbeg) then
#ifdef DOCONLOC
            do concurrent(i = 1:ntp) shared(tp)
#else
            do concurrent(i = 1:ntp)
#endif
               if (tp%lmask(i)) then
                  tp%ah(1, i) = 0.0_DP
                  tp%ah(2, i) = 0.0_DP
                  tp%ah(3, i) = 0.0_DP
               end if
            end do
            call tp%accel(nbody_system, param, t, lbeg)
         end if
#ifdef DOCONLOC
         do concurrent(i = 1:ntp) shared(tp)
#else
         do concurrent(i = 1:ntp)
#endif
            if (tp%lmask(i)) then
               tp%vh(:, i) = tp%vh(:, i) + tp%ah(:, i) * dt
            end if
         end do
      end associate

      return
   end subroutine whm_kick_vh_tp

   module subroutine whm_kick_yarkovsky_getacch_pl(self, nbody_system, param)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Calculate the Yarkovsky effect on massive bodies. 
      !! Based on Ferich, et al, 2022 (https://iopscience.iop.org/article/10.3847/1538-4365/ac8d60) and Veras, et al, 2015 (https://academic.oup.com/mnras/article/451/3/2814/1180328)
      implicit none

      ! Arguments
      class(whm_pl),           intent(inout) :: self
         !! whm massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters

      ! The force depends on the body's position and motion relative to the Sun, so it uses the heliocentric coordinates (which
      ! whm_coord_j2h_pl has brought up to date before each kick), not the Jacobi ones
      associate(pl => self)
         call swiftest_yarkovsky_getacch_pl_all(pl%nbody, pl%lmask(:), pl%mu(:), pl%mass(:), pl%radius(:), pl%rh(:, :), &
            pl%vh(:, :), pl%ah(:, :), pl%rot(:, :), pl%emissivity(:), pl%gamma(:), pl%albedo(:), &
            pl%rot_k(:), param%L_SUN_sys, param%inv_c2, param%sigma_sys, param%yark_radius_threshold_sys, &
            param%iyarkovsky_model, param%yark_rho_cp_sys)
      end associate
      
      return
   end subroutine whm_kick_yarkovsky_getacch_pl

end submodule s_whm_kick
