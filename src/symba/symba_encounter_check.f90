! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (symba) s_symba_encounter_check
   use swiftest
contains

   module function symba_encounter_check_pl(self, param, nbody_system, dt, irec) result(lany_encounter)
      !! author: David A. Minton
      !!
      !! Check for an encounter between massive bodies.
      !!
      implicit none
      ! Arguments
      class(symba_pl),            intent(inout)  :: self
         !! SyMBA test particle object
      class(swiftest_parameters), intent(inout)  :: param
         !! Current Swiftest run configuration parameters
      class(symba_nbody_system),  target, intent(inout)  :: nbody_system
         !! SyMBA nbody system object
      real(DP),                   intent(in)     :: dt
         !! step size
      integer(I4B),               intent(in)     :: irec
         !! Current recursion level
      ! Result
      logical                                   :: lany_encounter
         !! Returns true if there is at least one close encounter
      ! Internals
      integer(I8B) :: k, nenc
      integer(I4B) :: i, j, npl, nplm, nplt
      logical, dimension(:), allocatable :: lvdotr
      integer(I4B), dimension(:), allocatable :: index1, index2

      lany_encounter = .false.
      if (self%nbody == 0) return

      associate(pl => self, plpl_encounter => nbody_system%plpl_encounter, cb => nbody_system%cb)

         npl = pl%nbody
         nplm = pl%nplm
         nplt = npl - nplm

         pl%dt_shell = param%dt
         call pl%set_renc(irec)

         if (nplt == 0) then
            call encounter_check_all_plpl(param, npl, pl%rh, pl%vb, pl%renc, dt, nenc, index1, index2, lvdotr)
         else
            call encounter_check_all_plplm(param, nplm, nplt, pl%rh(:, 1:nplm), pl%vb(:, 1:nplm), pl%rh(:, nplm+1:npl), &
                  pl%vb(:, nplm+1:npl), pl%renc(1:nplm), pl%renc(nplm+1:npl), dt, nenc, index1, index2, lvdotr, &
                  GMcb=cb%Gmass)
         end if

         lany_encounter = nenc > 0_I8B
         if (lany_encounter) then
            call plpl_encounter%resize(nenc)
            plpl_encounter%lvdotr(1_I8B:nenc) = lvdotr(1_I8B:nenc)
            plpl_encounter%index1(1_I8B:nenc) = index1(1_I8B:nenc)
            plpl_encounter%index2(1_I8B:nenc) = index2(1_I8B:nenc)
         end if

         if (lany_encounter) then
            do k = 1_I8B, nenc
               plpl_encounter%t = nbody_system%t
               i = plpl_encounter%index1(k)
               j = plpl_encounter%index2(k)
               plpl_encounter%id1(k) = pl%id(i)
               plpl_encounter%id2(k) = pl%id(j)
               plpl_encounter%status(k) = ACTIVE
               plpl_encounter%level(k) = irec
               plpl_encounter%r1(:, k) = pl%rh(:, i)
               plpl_encounter%r2(:, k) = pl%rh(:, j)
               plpl_encounter%v1(:, k) = pl%vb(:, i) - cb%vb(:)
               plpl_encounter%v2(:, k) = pl%vb(:, j) - cb%vb(:)
               pl%lencounter(i) = .true.
               pl%lencounter(j) = .true.
               pl%levelg(i) = irec
               pl%levelm(i) = irec
               pl%levelg(j) = irec
               pl%levelm(j) = irec
               pl%nplenc(i) = pl%nplenc(i) + 1
               pl%nplenc(j) = pl%nplenc(j) + 1
            end do
         end if

      end associate

      return
   end function symba_encounter_check_pl


   module function symba_encounter_check_list_plpl(self, param, nbody_system, dt, irec) result(lany_encounter)
      !! author: David A. Minton
      !!
      !! Checks the active pl-pl encounters of the previous recursion level for encounters at level `irec`, and
      !! raises the recursion levels of the bodies and pairs that have one.
      implicit none
      class(symba_list_plpl),     intent(inout) :: self
         !! SyMBA pl-pl encounter list object
      class(swiftest_parameters), intent(inout) :: param
         !! Current Swiftest run configuration parameters
      class(symba_nbody_system),  target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      real(DP),                   intent(in)    :: dt
         !! step size
      integer(I4B),               intent(in)    :: irec
         !! Current recursion level
      logical                                   :: lany_encounter
         !! Returns true if there is at least one close encounter
      ! Internals
      integer(I8B), parameter   :: NSTACK = 64_I8B
      integer(I4B)              :: i, j
      integer(I8B)              :: k, lidx, nenc_enc, nkeep
      real(DP)                  :: dx, dy, dz, dvx, dvy, dvz
      real(DP)                  :: rlim2, rji2, rcrit12, rshell_irec
      logical,      dimension(NSTACK)         :: lenc_s
      integer(I8B), dimension(NSTACK)         :: eidx_s
      logical,      dimension(:), allocatable :: lenc_h
      integer(I8B), dimension(:), allocatable :: eidx_h
      class(symba_pl), pointer :: pl

      lany_encounter = .false.
      if (self%nenc == 0) return

      call symba_parts(nbody_system, pl=pl)
      nenc_enc = 0_I8B
      do k = 1_I8B, self%nenc
         if ((self%status(k) == ACTIVE) .and. (self%level(k) == irec - 1)) nenc_enc = nenc_enc + 1_I8B
      end do
      if (nenc_enc == 0_I8B) return

      ! Only the bodies in the list are checked, so their encounter radii at this level are computed here, as
      ! symba_util_set_renc would, rather than for every massive body
      rshell_irec = 1.0_DP
      do i = 1, irec
         rshell_irec = rshell_irec * RSHELL
      end do

      if (nenc_enc <= NSTACK) then
         call check_list_plpl(eidx_s, lenc_s)
      else
         allocate(eidx_h(nenc_enc), lenc_h(nenc_enc))
         call check_list_plpl(eidx_h, lenc_h)
      end if

      return

   contains

      subroutine check_list_plpl(eidx, lencounter)
         implicit none
         integer(I8B), dimension(:), intent(out) :: eidx
         logical,      dimension(:), intent(out) :: lencounter

         lidx = 0_I8B
         do k = 1_I8B, self%nenc
            if ((self%status(k) /= ACTIVE) .or. (self%level(k) /= irec - 1)) cycle
            lidx = lidx + 1_I8B
            eidx(lidx) = k
            lencounter(lidx) = .false.
         end do

#ifdef DOCONLOC
         do concurrent(lidx = 1_I8B:nenc_enc) shared(self, pl, eidx, lencounter, dt, rshell_irec) &
                       local(i, j, k, dx, dy, dz, dvx, dvy, dvz, rcrit12, rlim2, rji2)
#else
         do concurrent(lidx = 1_I8B:nenc_enc)
#endif
            k = eidx(lidx)
            i = self%index1(k)
            j = self%index2(k)
            ! Scalars, not arrays: LLVM Flang allocates local arrays on the heap in every iteration
            dx = pl%rh(1, j) - pl%rh(1, i); dy = pl%rh(2, j) - pl%rh(2, i); dz = pl%rh(3, j) - pl%rh(3, i)
            dvx = pl%vb(1, j) - pl%vb(1, i); dvy = pl%vb(2, j) - pl%vb(2, i); dvz = pl%vb(3, j) - pl%vb(3, i)
            rcrit12 = (pl%shell_radius(i) + pl%shell_radius(j)) * rshell_irec
            call encounter_check_one(dx, dy, dz, dvx, dvy, dvz, rcrit12, dt, lencounter(lidx), self%lvdotr(k))
            if (lencounter(lidx)) then
               ! Check to see if these are physically overlapping bodies first, which we should ignore. Overlap is measured
               ! at the separation at which the pair collides (symba_pl%collision_radius), so that the bodies that the
               ! collision check lets pass (LIPAD tracers, which collide at the radius of one of their planetesimals, and
               ! pairs that have just bounced) keep their mutual force at the deeper levels
               rlim2 = pl%collision_radius(i, j)**2
               rji2 = dx**2 + dy**2 + dz**2
               lencounter(lidx) = rji2 > rlim2
            end if
         end do

         ! A pair in which a body has a shape in use overlaps only when the other body's sphere is inside the shape's inner
         ! sphere: within the sum of the radii, the shape may still be clear of it (COLLISION_GEOMETRY)
         if (nbody_system%lshape_collisions) then
            do lidx = 1_I8B, nenc_enc
               if (lencounter(lidx)) cycle
               k = eidx(lidx)
               i = self%index1(k)
               j = self%index2(k)
               if ((swiftest_shape_index(nbody_system, i) == 0) .and. (swiftest_shape_index(nbody_system, j) == 0)) cycle
               dx = pl%rh(1, j) - pl%rh(1, i); dy = pl%rh(2, j) - pl%rh(2, i); dz = pl%rh(3, j) - pl%rh(3, i)
               dvx = pl%vb(1, j) - pl%vb(1, i); dvy = pl%vb(2, j) - pl%vb(2, i); dvz = pl%vb(3, j) - pl%vb(3, i)
               rcrit12 = (pl%shell_radius(i) + pl%shell_radius(j)) * rshell_irec
               call encounter_check_one(dx, dy, dz, dvx, dvy, dvz, rcrit12, dt, lencounter(lidx), self%lvdotr(k))
               if (lencounter(lidx)) lencounter(lidx) = (dx**2 + dy**2 + dz**2) > shape_overlap(i, j)**2
            end do
         end if

         nkeep = 0_I8B
         do lidx = 1_I8B, nenc_enc
            if (.not. lencounter(lidx)) cycle
            nkeep = nkeep + 1_I8B
            k = eidx(lidx)
            i = self%index1(k)
            j = self%index2(k)
            pl%levelg(i) = irec
            pl%levelm(i) = MAX(irec, pl%levelm(i))
            pl%levelg(j) = irec
            pl%levelm(j) = MAX(irec, pl%levelm(j))
            self%level(k) = irec
         end do
         lany_encounter = (nkeep > 0_I8B)
      end subroutine check_list_plpl


      function shape_overlap(i, j) result(rlim)
         !! Separation within which a pair with a shape in use surely overlaps: the inner radius of the larger shape plus the
         !! other body's share of the collision separation
         implicit none
         integer(I4B), intent(in) :: i, j
         real(DP)                 :: rlim
         integer(I4B) :: ki, kj, ia

         ki = swiftest_shape_index(nbody_system, i)
         kj = swiftest_shape_index(nbody_system, j)
         ia = i
         if (ki == 0) then
            ia = j
            ki = kj
         else if (kj > 0) then
            if (nbody_system%shapes(kj)%r_out > nbody_system%shapes(ki)%r_out) then
               ia = j
               ki = kj
            end if
         end if
         rlim = nbody_system%shapes(ki)%r_in + max(pl%collision_radius(i, j) - pl%radius(ia), 0.0_DP)
      end function shape_overlap

   end function symba_encounter_check_list_plpl


   module function symba_encounter_check_list_pltp(self, param, nbody_system, dt, irec) result(lany_encounter)
      !! author: David A. Minton
      !!
      !! Checks the active pl-tp encounters of the previous recursion level for encounters at level `irec`, and
      !! raises the recursion levels of the bodies and pairs that have one.
      implicit none
      class(symba_list_pltp),     intent(inout) :: self
         !! SyMBA pl-tp encounter list object
      class(swiftest_parameters), intent(inout) :: param
         !! Current Swiftest run configuration parameters
      class(symba_nbody_system),  target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      real(DP),                   intent(in)    :: dt
         !! step size
      integer(I4B),               intent(in)    :: irec
         !! Current recursion level
      logical                                   :: lany_encounter
         !! Returns true if there is at least one close encounter
      ! Internals
      integer(I8B), parameter   :: NSTACK = 64_I8B
      integer(I4B)              :: i, j
      integer(I8B)              :: k, lidx, nenc_enc, nkeep
      real(DP)                  :: dx, dy, dz, dvx, dvy, dvz
      real(DP)                  :: rlim2, rji2, rshell_irec
      logical,      dimension(NSTACK)         :: lenc_s
      integer(I8B), dimension(NSTACK)         :: eidx_s
      logical,      dimension(:), allocatable :: lenc_h
      integer(I8B), dimension(:), allocatable :: eidx_h
      class(symba_pl), pointer :: pl
      class(symba_tp), pointer :: tp

      lany_encounter = .false.
      if (self%nenc == 0) return

      call symba_parts(nbody_system, pl=pl, tp=tp)
      nenc_enc = 0_I8B
      do k = 1_I8B, self%nenc
         if ((self%status(k) == ACTIVE) .and. (self%level(k) == irec - 1)) nenc_enc = nenc_enc + 1_I8B
      end do
      if (nenc_enc == 0_I8B) return

      ! Only the bodies in the list are checked, so their encounter radii at this level are computed here, as
      ! symba_util_set_renc would, rather than for every massive body
      rshell_irec = 1.0_DP
      do i = 1, irec
         rshell_irec = rshell_irec * RSHELL
      end do

      if (nenc_enc <= NSTACK) then
         call check_list_pltp(eidx_s, lenc_s)
      else
         allocate(eidx_h(nenc_enc), lenc_h(nenc_enc))
         call check_list_pltp(eidx_h, lenc_h)
      end if

      return

   contains

      subroutine check_list_pltp(eidx, lencounter)
         implicit none
         integer(I8B), dimension(:), intent(out) :: eidx
         logical,      dimension(:), intent(out) :: lencounter

         lidx = 0_I8B
         do k = 1_I8B, self%nenc
            if ((self%status(k) /= ACTIVE) .or. (self%level(k) /= irec - 1)) cycle
            lidx = lidx + 1_I8B
            eidx(lidx) = k
            lencounter(lidx) = .false.
         end do
#ifdef DOCONLOC
         do concurrent(lidx = 1_I8B:nenc_enc) shared(self, pl, tp, eidx, lencounter, dt, rshell_irec) &
                       local(i, j, k, dx, dy, dz, dvx, dvy, dvz, rlim2, rji2)
#else
         do concurrent(lidx = 1_I8B:nenc_enc)
#endif
            k = eidx(lidx)
            i = self%index1(k)
            j = self%index2(k)
            ! Scalars, not arrays: LLVM Flang allocates local arrays on the heap in every iteration
            dx = tp%rh(1, j) - pl%rh(1, i); dy = tp%rh(2, j) - pl%rh(2, i); dz = tp%rh(3, j) - pl%rh(3, i)
            dvx = tp%vb(1, j) - pl%vb(1, i); dvy = tp%vb(2, j) - pl%vb(2, i); dvz = tp%vb(3, j) - pl%vb(3, i)
            call encounter_check_one(dx, dy, dz, dvx, dvy, dvz, pl%shell_radius(i) * rshell_irec, dt, &
                                       lencounter(lidx), self%lvdotr(k))
            if (lencounter(lidx)) then
               rlim2 = (pl%radius(i))**2
               rji2 = dx**2 + dy**2 + dz**2 ! Check to see if these are physically overlapping bodies first,
                                                ! which we should ignore
               lencounter(lidx) = rji2 > rlim2
            end if
         end do

         nkeep = 0_I8B
         do lidx = 1_I8B, nenc_enc
            if (.not. lencounter(lidx)) cycle
            nkeep = nkeep + 1_I8B
            k = eidx(lidx)
            i = self%index1(k)
            j = self%index2(k)
            pl%levelg(i) = irec
            pl%levelm(i) = MAX(irec, pl%levelm(i))
            tp%levelg(j) = irec
            tp%levelm(j) = MAX(irec, tp%levelm(j))
            self%level(k) = irec
         end do
         lany_encounter = (nkeep > 0_I8B)
      end subroutine check_list_pltp

   end function symba_encounter_check_list_pltp


   module function symba_encounter_check_tp(self, param, nbody_system, dt, irec) result(lany_encounter)
      !! author: David A. Minton
      !!
      !! Check for an encounter between test particles and massive bodies.
      !!
      implicit none
      ! Arguments
      class(symba_tp),            intent(inout) :: self
         !! SyMBA test particle object
      class(swiftest_parameters), intent(inout) :: param
         !! Current Swiftest run configuration parameters
      class(symba_nbody_system),  target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      real(DP),                   intent(in)    :: dt
         !! step size
      integer(I4B),               intent(in)    :: irec
         !! Current recursion level
      ! Result
      logical                                   :: lany_encounter
         !! Returns true if there is at least one close encounter
      ! Internals
      integer(I4B)                              :: plind, tpind
      integer(I8B)                              :: k, nenc
      logical,      dimension(:),   allocatable :: lvdotr
      integer(I4B), dimension(:),   allocatable :: index1, index2
      class(symba_pl), pointer :: pl

      lany_encounter = .false.
      if (self%nbody == 0 .or. nbody_system%pl%nbody == 0) return

      call symba_parts(nbody_system, pl=pl)
      associate(tp => self, ntp => self%nbody, npl => nbody_system%pl%nbody, cb => nbody_system%cb)
         pl%dt_shell = param%dt
         call pl%set_renc(irec)
         call encounter_check_all_pltp(param, npl, ntp, pl%rh, pl%vb, tp%rh, tp%vb, pl%renc, dt, &
                                       nenc, index1, index2, lvdotr)

         lany_encounter = nenc > 0
         if (lany_encounter) then
            associate(pltp_encounter => nbody_system%pltp_encounter)
               call pltp_encounter%resize(nenc)
               pltp_encounter%status(1:nenc) = ACTIVE
               pltp_encounter%level(1:nenc) = irec
               pltp_encounter%index1(1_I8B:nenc) = index1(1_I8B:nenc)
               pltp_encounter%index2(1_I8B:nenc) = index2(1_I8B:nenc)
               pltp_encounter%lvdotr(1_I8B:nenc) = lvdotr(1_I8B:nenc)
               pltp_encounter%id1(1:nenc) = pl%id(pltp_encounter%index1(1:nenc))
               pltp_encounter%id2(1:nenc) = tp%id(pltp_encounter%index2(1:nenc))
               ! pl%lencounter is reset at the start of the step (symba_step_reset_system); resetting it here
               ! would erase the flags set by the pl-pl check
               do k = 1_I8B, nenc
                  plind = pltp_encounter%index1(k)
                  tpind = pltp_encounter%index2(k)
                  pl%lencounter(plind) = .true.
                  pl%levelg(plind) = irec
                  pl%levelm(plind) = irec
                  tp%levelg(tpind) = irec
                  tp%levelm(tpind) = irec
                  pl%ntpenc(plind) = pl%ntpenc(plind) + 1
                  tp%nplenc(tpind) = tp%nplenc(tpind) + 1
               end do
            end associate
         end if
      end associate

      return
   end function symba_encounter_check_tp

end submodule s_symba_encounter_check
