! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(rmvs) s_rmvs_step
   use swiftest
   use shgrav
contains

   module subroutine rmvs_step_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step massive bodies and and active test particles ahead in heliocentric coordinates
      !! 
      !! Adapted from Hal Levison's Swift routine rmvs3_step.f
      !! Adapted from David E. Kaufmann's Swifter routine rmvs_step.f90
      implicit none
      ! Arguments
      class(rmvs_nbody_system),   intent(inout)  :: self   
         !! RMVS nbody system object
      class(swiftest_parameters), intent(inout)  :: param  
         !! Current run configuration parameters 
      real(DP),                   intent(in)    :: t     
         !! Current simulation time
      real(DP),                   intent(in)    :: dt    
         !! Current stepsiz
      ! Internals
      logical :: lencounter, lfirstpl
      real(DP), dimension(:,:), allocatable :: rbeg, rend, vbeg
      real(DP) :: phase0, phase1

      if ((self%tp%nbody == 0) .or. (self%pl%nbody == 0)) then
         call whm_step_system(self, param, t, dt)
      else
         select type(cb => self%cb)
         class is (rmvs_cb)
            select type(pl => self%pl)
            class is (rmvs_pl)
               select type(tp => self%tp)
               class is (rmvs_tp)
                  associate(nbody_system => self, ntp => tp%nbody, npl => pl%nbody)
                     allocate(rbeg, source=pl%rh)
                     allocate(vbeg, source=pl%vh)
                     call pl%set_beg_end(rbeg = rbeg, vbeg = vbeg)
                     ! ****** Check for close encounters ***** !
                     call pl%set_renc(RHSCALE)
                     lencounter = tp%encounter_check(param, nbody_system, dt)
                     if (lencounter) then
                        ! As in whm_step_system, which the step without encounters goes through: the kicks at the end of
                        ! the step use the central body's rotation phase at t + dt. The substeps of the encounter set the
                        ! phases of their own times, so those of the step are kept to restore.
                        phase0 = cb%rotphase
                        call cb%rotphase_update(param, dt)
                        phase1 = cb%rotphase_end
                        lfirstpl = pl%lfirst
                        pl%outer(0)%x(:, 1:npl) = rbeg(:, 1:npl)
                        pl%outer(0)%v(:, 1:npl) = vbeg(:, 1:npl)
                        call pl%step(nbody_system, param, t, dt) 
                        pl%outer(NTENC)%x(:, 1:npl) = pl%rh(:, 1:npl)
                        pl%outer(NTENC)%v(:, 1:npl) = pl%vh(:, 1:npl)
                        call rmvs_interp_out(cb, pl, dt)
                        call rmvs_step_out(nbody_system, param, t, dt, phase0, phase1) 
                        cb%rotphase = phase0
                        cb%rotphase_end = phase1
                        tp%lmask(1:ntp) = .not. tp%lmask(1:ntp)
                        ! The test particles that had no encounter take the whole step at once, so the planet positions
                        ! and the central body's non-spherical reflex must be those of the start and end of the step,
                        ! not of the last outer substep that rmvs_step_out left behind.
                        allocate(rend, source=pl%outer(NTENC)%x)
                        call pl%set_beg_end(rbeg = rbeg, rend = rend)
                        if (param%lnon_spherical_cb) call rmvs_set_cb_reflex(cb, pl, pl%rbeg, pl%rend)
                        tp%lfirst = .true.
                        call tp%step(nbody_system, param, t, dt)
                        tp%lmask(1:ntp) = .true.
                        pl%lfirst = lfirstpl
                        tp%lfirst = .true.
                        cb%rotphase = phase1
                     else
                        call whm_step_system(nbody_system, param, t, dt)
                     end if
                  end associate
               end select
            end select
         end select
      end if

      return
   end subroutine rmvs_step_system 


   subroutine rmvs_set_cb_reflex(cb, pl, rbeg, rend)
      !! author: David A. Minton
      !!
      !! Set the central body's reflex accelerations due to its non-spherical gravity field, cb%aoblbeg and cb%aoblend,
      !! from the massive body heliocentric positions at the beginning and end of a test particle step.
      implicit none
      ! Arguments
      class(rmvs_cb),           intent(inout) :: cb   
         !! RMVS central body object
      class(rmvs_pl),           intent(in)    :: pl   
         !! RMVS massive body object
      real(DP), dimension(:,:), intent(in)    :: rbeg 
         !! Massive body heliocentric positions at the beginning of the step
      real(DP), dimension(:,:), intent(in)    :: rend 
         !! Massive body heliocentric positions at the end of the step
      ! Internals
      integer(I4B) :: i, npl
      real(DP), dimension(:,:), allocatable :: aobl
      real(DP), dimension(NDIM) :: g_sph

      npl = pl%nbody
      cb%aoblbeg(:) = 0.0_DP
      cb%aoblend(:) = 0.0_DP
      if (npl == 0) return
      if (allocated(cb%c_lm)) then
         do i = 1, npl
            if (.not. pl%lmask(i)) cycle
            call shgrav_g_acc_one(cb%Gmass, cb%radius, cb%rotphase * DEG2RAD, rbeg(:, i), cb%c_lm, g_sph, &
                                  GMpl=pl%Gmass(i), aoblcb=cb%aoblbeg, rot=cb%rot)
            call shgrav_g_acc_one(cb%Gmass, cb%radius, cb%rotphase_end * DEG2RAD, rend(:, i), cb%c_lm, g_sph, &
                                  GMpl=pl%Gmass(i), aoblcb=cb%aoblend, rot=cb%rot)
         end do
      else
         allocate(aobl(NDIM, npl))
         call swiftest_obl_acc(npl, cb%Gmass, cb%j2rp2, cb%j4rp4, rbeg, pl%lmask, aobl, cb%rot * DEG2RAD, pl%Gmass, cb%aoblbeg)
         call swiftest_obl_acc(npl, cb%Gmass, cb%j2rp2, cb%j4rp4, rend, pl%lmask, aobl, cb%rot * DEG2RAD, pl%Gmass, cb%aoblend)
      end if

      return
   end subroutine rmvs_set_cb_reflex


   subroutine rmvs_interp_out(cb, pl, dt)
      !! author: David A. Minton
      !!
      !! Interpolate planet positions between two Keplerian orbits in outer encounter region
      !!
      !! Adapted from David E. Kaufmann's Swifter routine rmvs_interp_out.f90 
      !!
      !! Adapted from Hal Levison's Swift routine rmvs3_interp.f
      implicit none
      ! Arguments
      class(rmvs_cb),             intent(inout) :: cb      
         !! RMVS central body object
      class(rmvs_pl),             intent(inout) :: pl      
         !! RMVS massive body object
      real(DP),                   intent(in)    :: dt   
         !! Step size
      ! Internals
      integer(I4B)                              :: i, outer_index
      real(DP)                                  :: frac, dntenc
      real(DP),     dimension(:,:), allocatable :: xtmp, vtmp
      real(DP),     dimension(:),   allocatable :: GMcb, dto
      integer(I4B), dimension(:),   allocatable :: iflag
      character(len=STRMAX) :: message

      dntenc = real(NTENC, kind=DP)
      associate (npl => pl%nbody)
         allocate(xtmp, mold = pl%rh)
         allocate(vtmp, mold = pl%vh)
         allocate(GMcb(npl))
         allocate(dto(npl))
         allocate(iflag(npl))
         dto(1:npl) = dt / dntenc
         GMcb(1:npl) = cb%Gmass
         xtmp(:,1:npl) = pl%outer(0)%x(:, 1:npl)
         vtmp(:,1:npl) = pl%outer(0)%v(:, 1:npl)
         do outer_index = 1, NTENC - 1
            call swiftest_drift_one(GMcb(1:npl), xtmp(1,1:npl), xtmp(2,1:npl), xtmp(3,1:npl), &
                                        vtmp(1,1:npl), vtmp(2,1:npl), vtmp(3,1:npl), &
                                        dto(1:npl), iflag(1:npl))
            if (any(iflag(1:npl) /= 0)) then
               do i = 1, npl
                  if (iflag(i) /= 0) then
                     write(message, *) " Planet ", pl%id(i), " is lost!!!!!!!!!!",new_line('a'), &
                                       GMcb(i), dto(i),new_line('a'), &
                                       xtmp(:,i),new_line('a'), &
                                       vtmp(:,i),new_line('a'), &
                                       " STOPPING "
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT,message)
                     call base_util_exit(FAILURE)
                  end if
               end do
            end if
            frac = 1.0_DP - outer_index / dntenc
            pl%outer(outer_index)%x(:, 1:npl) = frac * xtmp(:, 1:npl)
            pl%outer(outer_index)%v(:, 1:npl) = frac * vtmp(:, 1:npl)
         end do
         xtmp(:, 1:npl) = pl%outer(NTENC)%x(:, 1:npl)
         vtmp(:, 1:npl) = pl%outer(NTENC)%v(:, 1:npl)
         do outer_index = NTENC - 1, 1, -1
            call swiftest_drift_one(GMcb(1:npl), xtmp(1,1:npl), xtmp(2,1:npl), xtmp(3,1:npl), &
                                        vtmp(1,1:npl), vtmp(2,1:npl), vtmp(3,1:npl), &
                                       -dto(1:npl), iflag(1:npl))
            if (any(iflag(1:npl) /= 0)) then
               do i = 1, npl
                  if (iflag(i) /= 0) then
                     write(message, *) " Planet ", pl%id(i), " is lost!!!!!!!!!!",new_line('a'), &
                                       GMcb(i), -dto(i), new_line('a'), &
                                       xtmp(:,i), new_line('a'), &
                                       vtmp(:,i), new_line('a'), &
                                       " STOPPING "
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT,message)
                     call base_util_exit(FAILURE)
                  end if
               end do
            end if
            frac = outer_index / dntenc
            pl%outer(outer_index)%x(:, 1:npl) = pl%outer(outer_index)%x(:, 1:npl) + frac * xtmp(:, 1:npl)
            pl%outer(outer_index)%v(:, 1:npl) = pl%outer(outer_index)%v(:, 1:npl) + frac * vtmp(:, 1:npl)
         end do
      end associate

      return
   end subroutine rmvs_interp_out   


   pure function rmvs_phase(phase0, rot, tau) result(phase)
      !! author: David A. Minton
      !!
      !! Rotation phase of the central body a time tau after it had phase0, as swiftest_drift_cb_rotphase_update computes it
      implicit none
      real(DP),                  intent(in) :: phase0 !! Rotation phase at the start (degrees)
      real(DP), dimension(NDIM), intent(in) :: rot    !! Spin vector of the central body (degrees / TU)
      real(DP),                  intent(in) :: tau    !! Time since the start
      real(DP)                              :: phase  !! Rotation phase (degrees)

      phase = mod(phase0 + norm2(rot) * tau, 360.0_DP)

   end function rmvs_phase


   subroutine rmvs_step_out(nbody_system, param, t, dt, phase0, phase1)
      !! author: David A. Minton
      !!
      !! Step ACTIVE test particles ahead in the outer encounter region, setting up and calling the inner region
      !!    integration if necessary
      !! 
      !! Adapted from Hal Levison's Swift routines rmvs3_step_out.f and rmvs3_step_out2.f
      !! Adapted from David E. Kaufmann's Swifter routines rmvs_step_out.f90 and rmvs_step_out2.f90
      implicit none
      ! Arguments
      class(rmvs_nbody_system),   intent(inout) :: nbody_system 
         !! RMVS nbody system object
      class(swiftest_parameters), intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                   intent(in)    :: t      
         !! Current simulation time
      real(DP),                   intent(in)    :: dt     
         !! Current stepsiz
      real(DP),                   intent(in)    :: phase0
         !! Rotation phase of the central body at the start of the step (degrees)
      real(DP),                   intent(in)    :: phase1
         !! Rotation phase of the central body at the end of the step (degrees)
      ! Internals
      integer(I4B)                              :: outer_index, j, i
      real(DP)                                  :: dto, outer_time
      logical                                   :: lencounter, lfirsttp

      select type(cb => nbody_system%cb)
      class is (rmvs_cb)
      select type(pl => nbody_system%pl)
      class is (rmvs_pl)
      select type(tp => nbody_system%tp)
      class is (rmvs_tp)
      associate(npl => pl%nbody, ntp => tp%nbody)
         dto = dt / NTENC
         where(tp%plencP(1:ntp) == 0)
            tp%lmask(1:ntp) = .false.
         elsewhere  
            tp%lperi(1:ntp) = .false.
         end where
         call pl%set_renc(RHPSCALE)
         do outer_index = 1, NTENC
            outer_time = t + (outer_index - 1) * dto
            ! The kicks of this outer substep see the central body at the rotation phases of its start and end
            cb%rotphase = rmvs_phase(phase0, cb%rot, (outer_index - 1) * dto)
            if (outer_index == NTENC) then
               cb%rotphase_end = phase1
            else
               cb%rotphase_end = rmvs_phase(phase0, cb%rot, outer_index * dto)
            end if
            call pl%set_beg_end(rbeg = pl%outer(outer_index - 1)%x(:, 1:npl), &
                                vbeg = pl%outer(outer_index - 1)%v(:, 1:npl), &
                                rend = pl%outer(outer_index    )%x(:, 1:npl))
            lencounter = tp%encounter_check(param, nbody_system, dto) 
            if (lencounter) then
               ! Interpolate planets in inner encounter region
               call rmvs_interp_in(nbody_system, param, dto, outer_index, phase0) 
               ! Step through the inner region
               call rmvs_step_in(nbody_system, param, outer_time, dto, outer_index, phase0)
            end if
            ! The central body's non-spherical reflex at this outer substep's interpolated planet positions. Every
            ! test particle that steps over the substep needs it, whether or not some other particle is in an
            ! encounter, so it is set after the inner-region step (Swift's rmvs3 getacch_tp and Swifter's
            ! whm_getacch_tp recompute it from the substep positions each time).
            if (param%lnon_spherical_cb) call rmvs_set_cb_reflex(cb, pl, pl%rbeg, pl%rend)
            if (lencounter) then
               lfirsttp = tp%lfirst
               tp%lfirst = .true.
               call tp%step(nbody_system, param, outer_time, dto)
               tp%lfirst = lfirsttp
            else
               call tp%step(nbody_system, param, outer_time, dto)
            end if
            do j = 1, npl
               if (pl%nenc(j) == 0) cycle
               tp%lfirst = .true.
               where((tp%plencP(1:ntp) == j) .and. (.not.tp%lmask(1:ntp)))
                  tp%lmask(1:ntp) = .true.
               end where 
            end do
         end do
      end associate
      end select
      end select
      end select

      return
   end subroutine rmvs_step_out


   subroutine rmvs_interp_in(nbody_system, param, dt, outer_index, phase0)
      !! author: David A. Minton
      !!
      !! Interpolate planet positions between two Keplerian orbits in inner encounter regio
      !!
      !! Adapted from David E. Kaufmann's Swifter routine rmvs_interp_in.f90 
      !!
      !! Adapted from Hal Levison's Swift routine rmvs3_interp.f
      implicit none
      ! Arguments
      class(rmvs_nbody_system),   intent(inout) :: nbody_system      
         !! RMVS nbody system object
      class(swiftest_parameters), intent(in)    :: param       
         !! Swiftest parameters file
      real(DP),                   intent(in)    :: dt          
         !! Step size
      integer(I4B),               intent(in)    :: outer_index 
         !! Outer substep number within current set
      real(DP),                   intent(in)    :: phase0
         !! Rotation phase of the central body at the start of the whole step (degrees)
      ! Internals
      integer(I4B)                              :: i, inner_index
      real(DP)                                  :: frac, dntphenc, rotphase_saved, rotphase_end_saved
      real(DP),     dimension(:,:), allocatable :: xtmp, vtmp, rh_original, ah_original
      real(DP),     dimension(:),   allocatable :: GMcb, dti
      integer(I4B), dimension(:),   allocatable :: iflag
      character(len=STRMAX) :: message

      select type(cb => nbody_system%cb)
      class is (rmvs_cb)
      select type(pl => nbody_system%pl)
      class is (rmvs_pl)
      associate (npl => nbody_system%pl%nbody)
         dntphenc = real(NTPHENC, kind=DP)
         ! The central body's field on the planets is evaluated at the rotation phase of each inner substep
         rotphase_saved = cb%rotphase
         rotphase_end_saved = cb%rotphase_end

         ! Set the endpoints of the inner region from the outer region values in the current outer step index
         pl%inner(0)%x(:, 1:npl) = pl%outer(outer_index - 1)%x(:, 1:npl)
         pl%inner(0)%v(:, 1:npl) = pl%outer(outer_index - 1)%v(:, 1:npl)
         pl%inner(NTPHENC)%x(:, 1:npl) = pl%outer(outer_index)%x(:, 1:npl)
         pl%inner(NTPHENC)%v(:, 1:npl) = pl%outer(outer_index)%v(:, 1:npl)

         allocate(xtmp,mold=pl%rh)
         allocate(vtmp,mold=pl%vh)
         allocate(GMcb(npl))
         allocate(dti(npl))
         allocate(iflag(npl))
         dti(1:npl) = dt / dntphenc
         GMcb(1:npl) = cb%Gmass
         xtmp(:, 1:npl) = pl%inner(0)%x(:, 1:npl)
         vtmp(:, 1:npl) = pl%inner(0)%v(:, 1:npl)

         if (param%lnon_spherical_cb) then
            allocate(rh_original, source=pl%rh)
            allocate(ah_original, source=pl%ah)
            pl%rh(:, 1:npl) = xtmp(:, 1:npl) ! Temporarily replace heliocentric position with inner substep values to calculate the 
                                             ! oblateness terms
         end if
         if (param%lnon_spherical_cb) then
            call set_inner_phase(0)
            call pl%accel_non_spherical_cb(nbody_system)
            pl%inner(0)%aobl(:, 1:npl) = pl%aobl(:, 1:npl) ! Save the oblateness acceleration on the planet for this substep
         end if

         do inner_index = 1, NTPHENC - 1
            call swiftest_drift_one(GMcb(1:npl), xtmp(1,1:npl), xtmp(2,1:npl), xtmp(3,1:npl), &
                                        vtmp(1,1:npl), vtmp(2,1:npl), vtmp(3,1:npl), &
                                        dti(1:npl), iflag(1:npl))
            if (any(iflag(1:npl) /= 0)) then
               do i = 1, npl
                  if (iflag(i) /=0) then
                     write(message, *) " Planet ", pl%id(i), " is lost!!!!!!!!!!", new_line('a'), &
                                       GMcb(i), dti(i), new_line('a'), &
                                       xtmp(:,i), new_line('a'), &
                                       vtmp(:,i), new_line('a'), &
                                       " STOPPING "
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                     call base_util_exit(FAILURE,param%display_unit)
                  end if
               end do
            end if
            frac = 1.0_DP - inner_index / dntphenc
            pl%inner(inner_index)%x(:, 1:npl) = frac * xtmp(:, 1:npl)
            pl%inner(inner_index)%v(:, 1:npl) = frac * vtmp(:, 1:npl)
         end do

         xtmp(:, 1:npl) = pl%inner(NTPHENC)%x(:, 1:npl)
         vtmp(:, 1:npl) = pl%inner(NTPHENC)%v(:, 1:npl)

         do inner_index = NTPHENC - 1, 1, -1
            call swiftest_drift_one(GMcb(1:npl), xtmp(1,1:npl), xtmp(2,1:npl), xtmp(3,1:npl), &
                                        vtmp(1,1:npl), vtmp(2,1:npl), vtmp(3,1:npl), &
                                        -dti(1:npl), iflag(1:npl))
            if (any(iflag(1:npl) /= 0)) then
               do i = 1, npl
                  if (iflag(i) /=0) then
                     write(*,*) " Planet ", pl%id(i), " is lost!!!!!!!!!!"
                     write(*,*) GMcb(i), -dti(i)
                     write(*,*) xtmp(:,i)
                     write(*,*) vtmp(:,i)
                     write(*,*) " STOPPING "
                     call base_util_exit(FAILURE,param%display_unit)
                  end if
               end do
            end if
            frac = inner_index / dntphenc
            pl%inner(inner_index)%x(:, 1:npl) = pl%inner(inner_index)%x(:, 1:npl) + frac * xtmp(:, 1:npl)
            pl%inner(inner_index)%v(:, 1:npl) = pl%inner(inner_index)%v(:, 1:npl) + frac * vtmp(:, 1:npl)

            if (param%lnon_spherical_cb) then
               pl%rh(:,1:npl) = pl%inner(inner_index)%x(:, 1:npl)
               call set_inner_phase(inner_index)
               call pl%accel_non_spherical_cb(nbody_system)
               pl%inner(inner_index)%aobl(:, 1:npl) = pl%aobl(:, 1:npl) 
            end if
         end do
         if (param%lnon_spherical_cb) then
            ! Calculate the final value of oblateness accelerations at the final inner substep
            pl%rh(:, 1:npl) = pl%inner(NTPHENC)%x(:, 1:npl)
            call set_inner_phase(NTPHENC)
            call pl%accel_non_spherical_cb(nbody_system)
            pl%inner(NTPHENC)%aobl(:, 1:npl) = pl%aobl(:, 1:npl) 
         end if
         ! Put the planet positions and accelerations back into place 
         if (allocated(rh_original)) call move_alloc(rh_original, pl%rh)
         if (allocated(ah_original)) call move_alloc(ah_original, pl%ah)
         cb%rotphase = rotphase_saved
         cb%rotphase_end = rotphase_end_saved
      end associate
      end select
      end select
      return

   contains

      subroutine set_inner_phase(k)
         !! Set both rotation phases of the central body to that of inner substep k, so the field does not depend on
         !! whether the system is at the start or the end of a kick
         integer(I4B), intent(in) :: k
         select type(cb => nbody_system%cb)
         class is (rmvs_cb)
            cb%rotphase = rmvs_phase(phase0, cb%rot, (outer_index - 1) * dt + k * (dt / dntphenc))
            cb%rotphase_end = cb%rotphase
         end select
      end subroutine set_inner_phase

   end subroutine rmvs_interp_in


   subroutine rmvs_step_in(nbody_system, param, outer_time, dto, outer_index, phase0)
      !! author: David A. Minton
      !!
      !! Step active test particles ahead in the inner encounter region
      !! 
      !! Adapted from Hal Levison's Swift routine rmvs3_step_in.f
      !! Adapted from David E. Kaufmann's Swifter routine rmvs_step_in.f90
      implicit none
      ! Arguments
      class(rmvs_nbody_system),   intent(inout) :: nbody_system !! RMVS nbody system object (heliocentric)
      class(swiftest_parameters), intent(inout) :: param      !! Current run configuration parameters 
      real(DP),                   intent(in)    :: outer_time !! Current time
      real(DP),                   intent(in)    :: dto        !! Outer step size
      integer(I4B),               intent(in)    :: outer_index !! Outer substep number within the step
      real(DP),                   intent(in)    :: phase0     !! Rotation phase of the central body at the start of the step
      ! Internals
      logical                                   :: lfirsttp
      integer(I4B)                              :: i, j, k
      real(DP)                                  :: dti, inner_time
      real(DP), dimension(:,:), allocatable     :: rpert

      select type(cb => nbody_system%cb)
      class is (rmvs_cb)
      select type(pl => nbody_system%pl)
      class is (rmvs_pl)
      select type(tp => nbody_system%tp)
      class is (rmvs_tp)
      associate(npl => pl%nbody)
         dti = dto / NTPHENC
         call rmvs_make_planetocentric(param, cb, pl, tp)
         do i = 1, npl
            if (pl%nenc(i) == 0) cycle
            select type(planetocen_system => pl%planetocentric(i))
            class is (rmvs_nbody_system)
               select type(cbenci => planetocen_system%cb)
               class is (rmvs_cb)
                  select type(plenci => planetocen_system%pl)
                  class is (rmvs_pl)
                     select type(tpenci => planetocen_system%tp)
                     class is (rmvs_tp)
                        associate(inner_index => tpenci%index)
                           ! The external perturbers act on the encountering test particles relative to the planet (see
                           ! rmvs_kick_getacch_tp), so their positions relative to it are stored at each inner substep
                           if (allocated(nbody_system%ext_pert)) then
                              if (nbody_system%ext_pert%npert > 0) then
                                 cbenci%Gmext = nbody_system%ext_pert%Gmass(1:nbody_system%ext_pert%npert)
                                 if (.not. allocated(rpert)) allocate(rpert(NDIM, nbody_system%ext_pert%npert))
                                 do k = 0, NTPHENC
                                    call swiftest_ext_pert_positions_cb(nbody_system%ext_pert, outer_time + k * dti, &
                                                                        cb%Gmass, npl, pl%Gmass, pl%inner(k)%x, rpert)
                                    do j = 1, nbody_system%ext_pert%npert
                                       rpert(:, j) = rpert(:, j) - pl%inner(k)%x(:, i)
                                    end do
                                    cbenci%inner(k)%rext = rpert
                                 end do
                              end if
                           end if
                           ! The planetocentric central body carries the field of the heliocentric one for the heliocentric
                           ! forces on the test particles (rmvs_kick_getacch_tp). It was copied when the run was set up, so
                           ! the parts that can change since are brought up to date here.
                           if (param%lnon_spherical_cb) then
                              cbenci%rot(:) = cb%rot(:)
                              cbenci%j2rp2 = cb%j2rp2
                              cbenci%j4rp4 = cb%j4rp4
                              cbenci%radius = cb%radius
                              if (allocated(cb%c_lm)) cbenci%c_lm = cb%c_lm
                           end if
                           ! There are inner encounters with this planet...switch to planetocentric coordinates to proceed
                           tpenci%lfirst = .true.
                           inner_time = outer_time
                           call rmvs_peri_tp(tpenci, pl, inner_time, dti, .true., 0, i, param) 
                           ! now step the encountering test particles fully through the inner encounter
                           lfirsttp = .true.
                           do inner_index = 1, NTPHENC ! Integrate over the encounter region, using the "substitute" planetocentric 
                                                       ! systems at each level
                              plenci%rh(:, 1:npl) = plenci%inner(inner_index - 1)%x(:, 1:npl)
                              call plenci%set_beg_end(rbeg = plenci%inner(inner_index - 1)%x, &
                                                      rend = plenci%inner(inner_index)%x)

                              if (param%lnon_spherical_cb) then
                                 cbenci%aoblbeg = cbenci%inner(inner_index - 1)%aobl(:, 1)
                                 cbenci%aoblend = cbenci%inner(inner_index    )%aobl(:, 1)
                                 ! The rotation phases of the heliocentric central body at the start and end of this substep
                                 cbenci%rotphase = rmvs_phase(phase0, cb%rot, (outer_index - 1) * dto &
                                                                               + (inner_index - 1) * dti)
                                 cbenci%rotphase_end = rmvs_phase(phase0, cb%rot, (outer_index - 1) * dto + inner_index * dti)
                              end if

                              call tpenci%step(planetocen_system, param, inner_time, dti)
                              do j = 1, pl%nenc(i)
                                 tpenci%rheliocentric(:, j) = tpenci%rh(:, j) + pl%inner(inner_index)%x(:,i)
                              end do
                              inner_time = outer_time + inner_index * dti
                              call rmvs_peri_tp(tpenci, pl, inner_time, dti, .false., inner_index, i, param) 
                           end do
                           tpenci%lmask(:) = .false.
                        end associate
                     end select
                  end select
               end select
            end select
         end do
         call rmvs_end_planetocentric(pl, tp)
      end associate
      end select
      end select
      end select
      return
   end subroutine rmvs_step_in


   subroutine rmvs_encounter_order(pl, tp, first, order)
      !! author: David A. Minton
      !!
      !! Group the indices of the encountering test particles by the planet they encounter, in one pass (a counting
      !! sort). The test particles encountering planet i are order(first(i):first(i) + pl%nenc(i) - 1), in increasing
      !! index order, as pack(..., tp%plencP == i) would give them.
      implicit none
      ! Arguments
      class(rmvs_pl),                          intent(in)  :: pl    
         !! RMVS massive body object
      class(rmvs_tp),                          intent(in)  :: tp    
         !! RMVS test particle object
      integer(I4B), dimension(:), allocatable, intent(out) :: first 
         !! Position in order of each planet's first encountering test particle
      integer(I4B), dimension(:), allocatable, intent(out) :: order 
         !! Test particle indices grouped by encountered planet
      ! Internals
      integer(I4B) :: i, j
      integer(I4B), dimension(:), allocatable :: next

      associate (npl => pl%nbody, ntp => tp%nbody)
         allocate(first(npl), next(npl))
         first(1) = 1
         do i = 2, npl
            first(i) = first(i - 1) + pl%nenc(i - 1)
         end do
         allocate(order(max(first(npl) + pl%nenc(npl) - 1, 0)))
         next(:) = first(:)
         do j = 1, ntp
            i = tp%plencP(j)
            if (i <= 0) cycle
            order(next(i)) = j
            next(i) = next(i) + 1
         end do
      end associate

      return
   end subroutine rmvs_encounter_order


   subroutine rmvs_make_planetocentric(param, cb, pl, tp)
      !! author: David A. Minton
      !!
      !! When encounters are detected, this method will call the interpolation methods for the planets and 
      !! creates a Swiftest test particle structure for each planet's encountering test particles to simplify the 
      !! planetocentric calculations. This subroutine is not based on an existing one from Swift and Swifter
      !!
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in)    :: param 
         !! Current run configuration paramete
      class(rmvs_cb),             intent(inout) :: cb     
         !! RMVS central body object
      class(rmvs_pl),             intent(inout) :: pl     
         !! RMVS massive body object
      class(rmvs_tp),             intent(inout) :: tp     
         !! RMVS test particle object

      ! Internals
      integer(I4B)                        :: i, j, inner_index, ipc2hc
      integer(I4B), dimension(:), allocatable :: first, order

      associate (npl => pl%nbody, ntp => tp%nbody)
         call rmvs_encounter_order(pl, tp, first, order)
         do i = 1, npl
            if (pl%nenc(i) == 0) cycle 
            ! There are inner encounters with this planet
            allocate(rmvs_tp :: pl%planetocentric(i)%tp)
            ! Create encountering test particle structure
            select type(cbenci => pl%planetocentric(i)%cb)
            class is (rmvs_cb)
               select type(plenci => pl%planetocentric(i)%pl)
               class is (rmvs_pl)
                  select type(tpenci => pl%planetocentric(i)%tp)
                  class is (rmvs_tp)
                     tpenci%lplanetocentric = .true.
                     associate(nenci => pl%nenc(i))
                        call tpenci%setup(nenci, param)
                        tpenci%cb_heliocentric = cb
                        tpenci%ipleP = i
                        tpenci%lmask(1:nenci) = .true.
                        tpenci%status(1:nenci) = ACTIVE
                        ! Grab all the encountering test particles and convert them to a planetocentric frame
                        associate(tpind => order(first(i):first(i) + nenci - 1))
                           tpenci%id(1:nenci) = tp%id(tpind)
                           do j = 1, NDIM 
                              tpenci%rheliocentric(j, 1:nenci) = tp%rh(j, tpind)
                              tpenci%rh(j, 1:nenci) = tpenci%rheliocentric(j, 1:nenci) - pl%inner(0)%x(j, i)
                              tpenci%vh(j, 1:nenci) = tp%vh(j, tpind) - pl%inner(0)%v(j, i)
                           end do
                           tpenci%lperi(1:nenci) = tp%lperi(tpind)
                           tpenci%peri(1:nenci) = tp%peri(tpind)
                           tpenci%plperP(1:nenci) = tp%plperP(tpind)
                        end associate
                        ! Make sure that the test particles get the planetocentric value of mu 
                        allocate(cbenci%inner(0:NTPHENC))
                        do inner_index = 0, NTPHENC 
                           allocate(plenci%inner(inner_index)%x, mold=pl%inner(inner_index)%x)
                           allocate(plenci%inner(inner_index)%v, mold=pl%inner(inner_index)%x)
                           allocate(cbenci%inner(inner_index)%x(NDIM,1))
                           allocate(cbenci%inner(inner_index)%v(NDIM,1))
                           cbenci%inner(inner_index)%x(:,1)    =  pl%inner(inner_index)%x(:, i) 
                           cbenci%inner(inner_index)%v(:,1)    =  pl%inner(inner_index)%v(:, i) 
                           plenci%inner(inner_index)%x(:,1)    = -cbenci%inner(inner_index)%x(:,1)
                           plenci%inner(inner_index)%v(:,1)    = -cbenci%inner(inner_index)%v(:,1)
   
                           if (param%lnon_spherical_cb) then
                              allocate(plenci%inner(inner_index)%aobl, mold=pl%inner(inner_index)%aobl)
                              allocate(cbenci%inner(inner_index)%aobl(NDIM,1))
                              cbenci%inner(inner_index)%aobl(:,1) =  pl%inner(inner_index)%aobl(:, i) 
                           end if
   
                           do j = 2, npl
                              ipc2hc = plenci%plind(j)
                              plenci%inner(inner_index)%x(:,j) = pl%inner(inner_index)%x(:, ipc2hc) &
                                                                 - cbenci%inner(inner_index)%x(:,1)
                              plenci%inner(inner_index)%v(:,j) = pl%inner(inner_index)%v(:, ipc2hc) &
                                                                 - cbenci%inner(inner_index)%v(:,1)
                           end do
                        end do
                        call tpenci%set_mu(cbenci)
                     end associate
                  end select
               end select
            end select
         end do
      end associate

      return
   end subroutine rmvs_make_planetocentric


   subroutine rmvs_peri_tp(tp, pl, t, dt, lfirst, inner_index, ipleP, param)
      !! author: David A. Minton
      !!
      !! Determine planetocentric pericenter passages for test particles in close encounters with a planet
      !! 
      !! Adapted from Hal Levison's Swift routine Adapted from Hal Levison's Swift routine util_peri.f
      !! Adapted from David E. Kaufmann's Swifter routine rmvs_peri.f90
      implicit none
      ! Arguments
      class(rmvs_tp),             intent(inout) :: tp        
         !! RMVS test particle object (planetocentric) 
      class(rmvs_pl),             intent(inout) :: pl        
         !! RMVS massive body object (heliocentric)
      real(DP),                   intent(in)    :: t         
         !! current time
      real(DP),                   intent(in)    :: dt        
         !! step size
      logical,                    intent(in)    :: lfirst    
         !! Logical flag indicating whether current invocation is the first
      integer(I4B),               intent(in)    :: inner_index 
         !! Outer substep number within current set
      integer(I4B),               intent(in)    :: ipleP     
         !!  index of RMVS planet being closely encountered
      class(swiftest_parameters), intent(in)    :: param    
         !! Current run configuration parameters
      ! Internals
      integer(I4B)              :: i
      real(DP)                  :: r2, mu, rhill2, vdotr, a, peri, capm, tperi

      rhill2 = pl%rhill(ipleP)**2
      mu = pl%Gmass(ipleP)
      associate(nenc => tp%nbody, xpc => tp%rh, vpc => tp%vh)
         if (lfirst) then
            do i = 1, nenc
               if (tp%lmask(i)) then
                  vdotr = dot_product(xpc(:, i), vpc(:, i))
                  if (vdotr > 0.0_DP) then
                     tp%isperi(i) = 1
                  else
                     tp%isperi(i) = -1
                  end if
               end if
            end do
         else
            do i = 1, nenc
               if (tp%lmask(i)) then
                  vdotr = dot_product(xpc(:, i), vpc(:, i))
                  if (tp%isperi(i) == -1) then
                     if (vdotr >= 0.0_DP) then
                        tp%isperi(i) = 0
                        call swiftest_orbel_xv2aqt(mu, xpc(1,i), xpc(2,i), xpc(3,i), vpc(1,i), vpc(2,i), vpc(3,i), &
                                          a, peri, capm, tperi)
                        r2 = dot_product(xpc(:, i), xpc(:, i))
                        if ((abs(tperi) > FACQDT * dt) .or. (r2 > rhill2)) peri = sqrt(r2)
                        ! TODO: write Arrow IPC encounter output writer for RMVS
                        if (tp%lperi(i)) then
                           if (peri < tp%peri(i)) then
                              tp%peri(i) = peri
                              tp%plperP(i) = ipleP
                           end if
                        else
                           tp%lperi(i) = .true.
                           tp%peri(i) = peri
                           tp%plperP(i) = ipleP
                        end if
                     end if
                  else
                     if (vdotr > 0.0_DP) then
                        tp%isperi(i) = 1
                     else
                        tp%isperi(i) = -1
                     end if
                  end if
               end if
            end do                   
         end if
         end associate
      return

   end subroutine rmvs_peri_tp


   subroutine rmvs_end_planetocentric(pl, tp)
      !! author: David A. Minton
      !!
      !! Deallocates all of the encountering particle data structures for next time
      !!
      implicit none
      ! Arguments
      class(rmvs_pl), intent(inout) :: pl     !! RMVS massive body object
      class(rmvs_tp), intent(inout) :: tp     !! RMVS test particle objec
      ! Internals
      integer(I4B) :: i, j, inner_index
      integer(I4B), dimension(:), allocatable :: first, order

      associate (npl => pl%nbody, ntp => tp%nbody)
         call rmvs_encounter_order(pl, tp, first, order)
         do i = 1, npl
            if (pl%nenc(i) == 0) cycle
            select type(cbenci => pl%planetocentric(i)%cb)
            class is (rmvs_cb)
               select type(plenci => pl%planetocentric(i)%pl)
               class is (rmvs_pl)
                  select type(tpenci => pl%planetocentric(i)%tp)
                  class is (rmvs_tp)
                     associate(nenci => pl%nenc(i), tpind => order(first(i):first(i) + pl%nenc(i) - 1))

                        ! Copy the results of the integration back over and shift back to heliocentric reference
                        tp%status(tpind(1:nenci)) = tpenci%status(1:nenci) 
                        tp%lmask(tpind(1:nenci)) = tpenci%lmask(1:nenci) 
                        do j = 1, NDIM
                           tp%rh(j, tpind(1:nenci)) = tpenci%rh(j,1:nenci) + pl%inner(NTPHENC)%x(j, i)
                           tp%vh(j, tpind(1:nenci)) = tpenci%vh(j,1:nenci) + pl%inner(NTPHENC)%v(j, i)
                        end do
                        tp%lperi(tpind(1:nenci)) = tpenci%lperi(1:nenci)
                        tp%peri(tpind(1:nenci)) = tpenci%peri(1:nenci)
                        tp%plperP(tpind(1:nenci)) = tpenci%plperP(1:nenci)
                        deallocate(pl%planetocentric(i)%tp)
                        deallocate(cbenci%inner)
                        do inner_index = 0, NTPHENC 
                           deallocate(plenci%inner(inner_index)%x) 
                           deallocate(plenci%inner(inner_index)%v) 
                           if (allocated(plenci%inner(inner_index)%aobl))  deallocate(plenci%inner(inner_index)%aobl)
                        end do
                     end associate
                  end select
               end select
            end select
         end do
      end associate
      return
   end subroutine rmvs_end_planetocentric
   
end submodule s_rmvs_step
