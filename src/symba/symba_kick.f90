! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(symba) s_symba_kick
   use swiftest
contains

   module subroutine symba_kick_getacch_int_pl(self, param)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations of massive bodies, with no mutual interactions between bodies
      !! below GMTINY
      !!
      !! Adapted from Hal Levison's Swift routine symba5_helio_getacch.f
      !! Adapted from David E. Kaufmann's Swifter routine helio_kick_getacch_int.f90
      implicit none
      ! Arguments
      class(symba_pl),            intent(inout) :: self
         !! SyMBA massive body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current Swiftest run configuration parameter

      if (param%lflatten_interactions) then
         call swiftest_kick_getacch_int_all(self%nbody, self%nplplm, self%k_plpl, self%rh, self%Gmass, self%radius, self%ah)
      else
         call swiftest_kick_getacch_int_all(self%nbody, self%nplm, self%rh, self%Gmass, self%radius, self%ah)
      end if

      return
   end subroutine symba_kick_getacch_int_pl


   module subroutine symba_kick_getacch_pl(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! Compute heliocentric accelerations of massive bodies
      !!
      !! Adapted from David E. Kaufmann's Swifter routine symba_kick_getacch.f90
      !! Adapted from Hal Levison's Swift routine symba5_kick_getacch.f
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: self
         !! SyMBA massive body particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current simulation time
      ! Internals
      integer(I4B) :: i, j
      integer(I8B) :: k
      real(DP)     :: rx, ry, rz, rji2, rlim, rlim2, irij3, faci, facj
      class(symba_nbody_system), pointer :: sys

      if (self%nbody == 0) then
         if (param%lnon_spherical_cb) nbody_system%cb%aobl = 0.0_DP
         return
      end if
      call symba_parts(nbody_system, sys=sys)
      associate(nbody_system => sys)
         associate(pl => self, npl => self%nbody, plpl_encounter => nbody_system%plpl_encounter)
            ! Apply kicks to all bodies (including those in the encounter list)
            call helio_kick_getacch_pl(pl, nbody_system, param, t)
            if (plpl_encounter%nenc > 0_I8B) then
               ! Directly remove kicks for pairs in the encounter list without allocating O(npl) workspace.
               do k = 1_I8B, plpl_encounter%nenc
                  i = plpl_encounter%index1(k)
                  j = plpl_encounter%index2(k)
                  ! Pairs that do not interact were never added by accel_int, so there is nothing to remove
                  if (.not. swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(j), pl%GMtiny, pl%GMfull)) cycle
                  rx = pl%rh(1, j) - pl%rh(1, i)
                  ry = pl%rh(2, j) - pl%rh(2, i)
                  rz = pl%rh(3, j) - pl%rh(3, i)
                  rji2 = rx * rx + ry * ry + rz * rz
                  rlim = pl%radius(i) + pl%radius(j)
                  rlim2 = rlim * rlim
                  if (rji2 > rlim2) then
                     irij3 = 1.0_DP / (rji2 * sqrt(rji2))
                     faci = pl%Gmass(i) * irij3
                     facj = pl%Gmass(j) * irij3
                     pl%ah(1, i) = pl%ah(1, i) - facj * rx
                     pl%ah(2, i) = pl%ah(2, i) - facj * ry
                     pl%ah(3, i) = pl%ah(3, i) - facj * rz
                     pl%ah(1, j) = pl%ah(1, j) + faci * rx
                     pl%ah(2, j) = pl%ah(2, j) + faci * ry
                     pl%ah(3, j) = pl%ah(3, j) + faci * rz
                  end if
               end do
            end if

         end associate
      end associate

      return
   end subroutine symba_kick_getacch_pl


   module subroutine symba_kick_getacch_tp(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! Compute heliocentric accelerations of test particles
      !!
      !! Adapted from David E. Kaufmann's Swifter routine symba_kick_getacch_tp.f90
      !! Adapted from Hal Levison's Swift routine symba5_kick_getacch.f
      implicit none
      ! Arguments
      class(symba_tp),              intent(inout) :: self
         !! SyMBA test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      ! Internals
      integer(I4B)              :: i, j
      integer(I8B)              :: k
      real(DP)                  :: rjj, fac
      real(DP), dimension(NDIM) :: dx
      real(DP), dimension(:,:), pointer :: rpl
      class(symba_nbody_system), pointer :: sys

      if (self%nbody == 0) return
      call symba_parts(nbody_system, sys=sys)
      associate(nbody_system => sys)
         associate(tp => self, cb => nbody_system%cb, pl => nbody_system%pl, &
            pltp_encounter => nbody_system%pltp_encounter, npltpenc => nbody_system%pltp_encounter%nenc)
            call helio_kick_getacch_tp(tp, nbody_system, param, t)
            ! Remove accelerations from encountering pairs
            rpl => pl%r_at(t)
            do k = 1, npltpenc
               if (pltp_encounter%status(k) /= ACTIVE) cycle
               i = pltp_encounter%index1(k)
               j = pltp_encounter%index2(k)
               if (i <= 0 .or. j <= 0) cycle
               if (tp%lmask(j)) then
                  dx(:) = tp%rh(:, j) - rpl(:, i)
                  rjj = dot_product(dx(:), dx(:))
                  fac = pl%Gmass(i) / (rjj * sqrt(rjj))
                  tp%ah(:, j) = tp%ah(:, j) + fac * dx(:)
               end if
            end do
         end associate
      end associate
      return
   end subroutine symba_kick_getacch_tp


   module subroutine symba_kick_vb_pl(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kick barycentric velocities of massive bodies in SyMBA, reusing full end-of-step accelerations from the previous step
      !! on the opening kick and saving/restoring encounter-pair accelerations on the closing kick so the cached ah remains
      !! exact across both encounter and non-encounter steps.
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: self
         !! SyMBA massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      logical,                      intent(in)    :: lbeg
         !! Logical flag indicating whether this is the beginning of the half step or not
      ! Internals
      integer(I4B), parameter :: NSMALL = 64
      integer(I4B) :: i, j, npl
      integer(I8B) :: k, nenc
      real(DP)     :: rx, ry, rz, rji2, rlim, rlim2, irij3, faci, facj
      real(DP), dimension(NDIM, NSMALL) :: save_i_s, save_j_s
      logical,  dimension(NSMALL)       :: lsub_s
      real(DP), dimension(:,:), allocatable :: save_i_h, save_j_h
      logical,  dimension(:),   allocatable :: lsub_h
      class(symba_nbody_system), pointer :: sys

      if (self%nbody == 0) return

      call symba_parts(nbody_system, sys=sys)
      associate(pl => self, npl_a => self%nbody, plpl_encounter => sys%plpl_encounter)
         npl = npl_a
         if (lbeg) then
            call pl%set_beg_end(rbeg = pl%rh, tbeg = t)
            if (pl%lfirst .or. swiftest_obl_spin_turns(sys, param)) then
               do i = 1, npl
                  pl%ah(1, i) = 0.0_DP
                  pl%ah(2, i) = 0.0_DP
                  pl%ah(3, i) = 0.0_DP
               end do
               call helio_kick_getacch_pl(pl, sys, param, t)
               pl%lfirst = .false.
            end if
         else
            call pl%set_beg_end(rend = pl%rh, tend = t)
            do i = 1, npl
               pl%ah(1, i) = 0.0_DP
               pl%ah(2, i) = 0.0_DP
               pl%ah(3, i) = 0.0_DP
            end do
            call helio_kick_getacch_pl(pl, sys, param, t)
         end if

         if (param%lnon_spherical_cb) call swiftest_obl_kick_cb_spin(sys, param, t, dt, merge(1, 2, lbeg), &
                                                                     lreflex=.false., ltp=.false., lext=.false.)

         nenc = plpl_encounter%nenc
         if (nenc > 0_I8B) then
            if (lbeg) then
               call apply_enc_sub(lsub_s, save_i_s, save_j_s, .false.)
            else if (nenc <= int(NSMALL, kind=I8B)) then
               call apply_enc_sub(lsub_s, save_i_s, save_j_s, .true.)
            else
               allocate(save_i_h(NDIM, nenc), save_j_h(NDIM, nenc), lsub_h(nenc))
               call apply_enc_sub(lsub_h, save_i_h, save_j_h, .true.)
            end if
         end if

         do i = 1, npl
            if (pl%lmask(i)) then
               pl%vb(1, i) = pl%vb(1, i) + pl%ah(1, i) * dt
               pl%vb(2, i) = pl%vb(2, i) + pl%ah(2, i) * dt
               pl%vb(3, i) = pl%vb(3, i) + pl%ah(3, i) * dt
            end if
         end do
         if (param%lenergy .and. allocated(sys%ledger_accel)) then
            call sys%book_ledger_kick(pl, pl%vb, dt, lbarycentric=.true.)
         end if

         if ((nenc > 0_I8B) .and. (.not. lbeg)) then
            if (nenc <= int(NSMALL, kind=I8B)) then
               call restore_enc_sub(lsub_s, save_i_s, save_j_s)
            else
               call restore_enc_sub(lsub_h, save_i_h, save_j_h)
            end if
         end if
      end associate

      return

   contains

      subroutine apply_enc_sub(lsub, save_i, save_j, lsave)
         implicit none
         logical,  dimension(*),       intent(out) :: lsub
         real(DP), dimension(NDIM, *), intent(out) :: save_i, save_j
         logical,                      intent(in)  :: lsave
         associate(pl => self, plpl_encounter => sys%plpl_encounter)
            do k = 1_I8B, nenc
               i = plpl_encounter%index1(k)
               j = plpl_encounter%index2(k)
               if (.not. swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(j), pl%GMtiny, pl%GMfull)) then
                  if (lsave) lsub(k) = .false.
                  cycle
               end if
               rx = pl%rh(1, j) - pl%rh(1, i)
               ry = pl%rh(2, j) - pl%rh(2, i)
               rz = pl%rh(3, j) - pl%rh(3, i)
               rji2 = rx * rx + ry * ry + rz * rz
               rlim = pl%radius(i) + pl%radius(j)
               rlim2 = rlim * rlim
               if (rji2 > rlim2) then
                  if (lsave) then
                     lsub(k) = .true.
                     save_i(1, k) = pl%ah(1, i); save_i(2, k) = pl%ah(2, i); save_i(3, k) = pl%ah(3, i)
                     save_j(1, k) = pl%ah(1, j); save_j(2, k) = pl%ah(2, j); save_j(3, k) = pl%ah(3, j)
                  end if
                  irij3 = 1.0_DP / (rji2 * sqrt(rji2))
                  faci = pl%Gmass(i) * irij3
                  facj = pl%Gmass(j) * irij3
                  pl%ah(1, i) = pl%ah(1, i) - facj * rx
                  pl%ah(2, i) = pl%ah(2, i) - facj * ry
                  pl%ah(3, i) = pl%ah(3, i) - facj * rz
                  pl%ah(1, j) = pl%ah(1, j) + faci * rx
                  pl%ah(2, j) = pl%ah(2, j) + faci * ry
                  pl%ah(3, j) = pl%ah(3, j) + faci * rz
               else
                  if (lsave) lsub(k) = .false.
               end if
            end do
         end associate
      end subroutine apply_enc_sub

      subroutine restore_enc_sub(lsub, save_i, save_j)
         implicit none
         logical,  dimension(*),       intent(in) :: lsub
         real(DP), dimension(NDIM, *), intent(in) :: save_i, save_j
         associate(pl => self, plpl_encounter => sys%plpl_encounter)
            do k = nenc, 1_I8B, -1_I8B
               if (.not. lsub(k)) cycle
               i = plpl_encounter%index1(k)
               j = plpl_encounter%index2(k)
               pl%ah(1, i) = save_i(1, k); pl%ah(2, i) = save_i(2, k); pl%ah(3, i) = save_i(3, k)
               pl%ah(1, j) = save_j(1, k); pl%ah(2, j) = save_j(2, k); pl%ah(3, j) = save_j(3, k)
            end do
         end associate
      end subroutine restore_enc_sub

   end subroutine symba_kick_vb_pl


   module subroutine symba_kick_vb_tp(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kick barycentric velocities of test particles in SyMBA, reusing full end-of-step accelerations from the previous
      !! step on the opening kick and saving/restoring encounter-pair accelerations on the closing kick.
      implicit none
      ! Arguments
      class(symba_tp),              intent(inout) :: self
         !! SyMBA test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      logical,                      intent(in)    :: lbeg
         !! Logical flag indicating whether this is the beginning of the half step or not
      ! Internals
      integer(I4B), parameter :: NSMALL = 64
      integer(I4B) :: i, j, ntp
      integer(I8B) :: k, nenc
      real(DP)     :: dx, dy, dz, rjj, fac
      real(DP), dimension(:,:), pointer     :: rpl
      real(DP), dimension(NDIM, NSMALL)     :: save_s
      logical,  dimension(NSMALL)           :: lsub_s
      real(DP), dimension(:,:), allocatable :: save_h
      logical,  dimension(:),   allocatable :: lsub_h
      class(symba_nbody_system), pointer    :: sys

      if (self%nbody == 0) return

      call symba_parts(nbody_system, sys=sys)
      associate(tp => self, ntp_a => self%nbody, pl => sys%pl, pltp_encounter => sys%pltp_encounter)
         ntp = ntp_a
         if (lbeg) then
            if (tp%lfirst .or. swiftest_obl_spin_turns(sys, param)) then
               do i = 1, ntp
                  if (tp%lmask(i)) then
                     tp%ah(1, i) = 0.0_DP
                     tp%ah(2, i) = 0.0_DP
                     tp%ah(3, i) = 0.0_DP
                  end if
               end do
               call helio_kick_getacch_tp(tp, sys, param, t)
               tp%lfirst = .false.
            end if
         else
            do i = 1, ntp
               if (tp%lmask(i)) then
                  tp%ah(1, i) = 0.0_DP
                  tp%ah(2, i) = 0.0_DP
                  tp%ah(3, i) = 0.0_DP
               end if
            end do
            call helio_kick_getacch_tp(tp, sys, param, t)
         end if

         nenc = pltp_encounter%nenc
         if (nenc > 0_I8B) then
            rpl => pl%r_at(t)
            if (lbeg) then
               call apply_enc_sub_tp(lsub_s, save_s, .false.)
            else if (nenc <= int(NSMALL, kind=I8B)) then
               call apply_enc_sub_tp(lsub_s, save_s, .true.)
            else
               allocate(save_h(NDIM, nenc), lsub_h(nenc))
               call apply_enc_sub_tp(lsub_h, save_h, .true.)
            end if
         end if

         do i = 1, ntp
            if (tp%lmask(i)) then
               tp%vb(1, i) = tp%vb(1, i) + tp%ah(1, i) * dt
               tp%vb(2, i) = tp%vb(2, i) + tp%ah(2, i) * dt
               tp%vb(3, i) = tp%vb(3, i) + tp%ah(3, i) * dt
            end if
         end do

         if ((nenc > 0_I8B) .and. (.not. lbeg)) then
            if (nenc <= int(NSMALL, kind=I8B)) then
               call restore_enc_sub_tp(lsub_s, save_s)
            else
               call restore_enc_sub_tp(lsub_h, save_h)
            end if
         end if
      end associate

      return

   contains

      subroutine apply_enc_sub_tp(lsub, save_tp, lsave)
         implicit none
         logical,  dimension(*),       intent(out) :: lsub
         real(DP), dimension(NDIM, *), intent(out) :: save_tp
         logical,                      intent(in)  :: lsave
         associate(tp => self, pl => sys%pl, pltp_encounter => sys%pltp_encounter)
            do k = 1_I8B, nenc
               if (pltp_encounter%status(k) /= ACTIVE) then
                  if (lsave) lsub(k) = .false.
                  cycle
               end if
               i = pltp_encounter%index1(k)
               j = pltp_encounter%index2(k)
               if ((i <= 0) .or. (j <= 0)) then
                  if (lsave) lsub(k) = .false.
                  cycle
               end if
               if (tp%lmask(j)) then
                  if (lsave) then
                     lsub(k) = .true.
                     save_tp(1, k) = tp%ah(1, j); save_tp(2, k) = tp%ah(2, j); save_tp(3, k) = tp%ah(3, j)
                  end if
                  dx = tp%rh(1, j) - rpl(1, i)
                  dy = tp%rh(2, j) - rpl(2, i)
                  dz = tp%rh(3, j) - rpl(3, i)
                  rjj = dx * dx + dy * dy + dz * dz
                  fac = pl%Gmass(i) / (rjj * sqrt(rjj))
                  tp%ah(1, j) = tp%ah(1, j) + fac * dx
                  tp%ah(2, j) = tp%ah(2, j) + fac * dy
                  tp%ah(3, j) = tp%ah(3, j) + fac * dz
               else
                  if (lsave) lsub(k) = .false.
               end if
            end do
         end associate
      end subroutine apply_enc_sub_tp

      subroutine restore_enc_sub_tp(lsub, save_tp)
         implicit none
         logical,  dimension(*),       intent(in) :: lsub
         real(DP), dimension(NDIM, *), intent(in) :: save_tp
         associate(tp => self, pltp_encounter => sys%pltp_encounter)
            do k = nenc, 1_I8B, -1_I8B
               if (.not. lsub(k)) cycle
               j = pltp_encounter%index2(k)
               tp%ah(1, j) = save_tp(1, k); tp%ah(2, j) = save_tp(2, k); tp%ah(3, j) = save_tp(3, k)
            end do
         end associate
      end subroutine restore_enc_sub_tp

   end subroutine symba_kick_vb_tp


   module subroutine symba_kick_list_plpl(self, nbody_system, dt, irec, sgn, sub, nsub)
      !! author: David A. Minton
      !!
      !! Kick barycentric velocities of massive bodies within SyMBA recursion.
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_kick.f90
      !! Adapted from Hal Levison's Swift routine symba5_kick.f
      implicit none
      ! Arguments
      class(symba_list_plpl),    intent(in)    :: self
         !! SyMBA pl-pl encounter list object
      class(symba_nbody_system), target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      real(DP),                  intent(in)    :: dt
         !! step size
      integer(I4B),              intent(in)    :: irec
         !! Current recursion level
      integer(I4B),              intent(in)    :: sgn
         !! sign to be applied to acceleration
      integer(I8B), dimension(:), intent(in), optional :: sub
         !! List indices that contain every entry that can take part at this level (default: all of them)
      integer(I8B),              intent(in), optional :: nsub
         !! Valid element count in `sub` (default: size(sub))
      ! Internals
      integer(I8B), parameter   :: NSTACK = 64_I8B
      integer(I4B)              :: i, j, irm1, irecl, id, id_book
      integer(I8B)              :: k, kk, ncand, ngood
      real(DP)                  :: r, rr, ri, ris, rim1, r2, ir3, fac, faci, facj, Gm_on_i, Gm_on_j
      real(DP), dimension(NDIM) :: dx
      logical,      dimension(NSTACK)         :: lkeep_s
      integer(I8B), dimension(NSTACK)         :: good_idx_s
      logical,      dimension(:), allocatable :: lkeep_h
      integer(I8B), dimension(:), allocatable :: good_idx_h
      real(DP),     dimension(:,:), allocatable :: anc, vb0
      class(symba_pl), pointer  :: pl

      if (self%nenc == 0) return

      call symba_parts(nbody_system, pl=pl)
      associate(npl => pl%nbody, nenc => self%nenc)
         id_book = 0
         if (npl == 0) return

         irm1 = irec - 1

         if (sgn < 0) then
            irecl = irec - 1
         else
            irecl = irec
         end if

         ncand = nenc
         if (present(sub)) then
            if (present(nsub)) then
               ncand = nsub
            else
               ncand = size(sub, kind=I8B)
            end if
         end if
         if (ncand == 0_I8B) return

         if (ncand <= NSTACK) then
            call run_kick_plpl(good_idx_s, lkeep_s)
         else
            allocate(good_idx_h(ncand), lkeep_h(ncand))
            call run_kick_plpl(good_idx_h, lkeep_h)
         end if
      end associate

      return

   contains

      subroutine run_kick_plpl(good_idx, lkeep)
         implicit none
         integer(I8B), dimension(:), intent(out) :: good_idx
         logical,      dimension(:), intent(out) :: lkeep

         ngood = 0_I8B
         do kk = 1_I8B, ncand
            k = kk
            if (present(sub)) k = sub(kk)
            if (self%status(k) /= ACTIVE) cycle
            i = self%index1(k)
            j = self%index2(k)
            if ((i <= 0) .or. (j <= 0)) cycle
            if ((pl%levelg(i) >= irm1) .and. (pl%levelg(j) >= irm1)) then
               ngood = ngood + 1_I8B
               good_idx(ngood) = k
            end if
         end do
         if (ngood == 0_I8B) return

         do kk = 1_I8B, ngood
            i = self%index1(good_idx(kk))
            j = self%index2(good_idx(kk))
            pl%ah(1, i) = 0.0_DP; pl%ah(2, i) = 0.0_DP; pl%ah(3, i) = 0.0_DP
            pl%ah(1, j) = 0.0_DP; pl%ah(2, j) = 0.0_DP; pl%ah(3, j) = 0.0_DP
         end do

         lkeep(1:ngood) = .true.
         do kk = 1_I8B, ngood
            i = self%index1(good_idx(kk))
            j = self%index2(good_idx(kk))
            ri = (pl%shell_radius(i) + pl%shell_radius(j))**2 &
                 * (RSHELL**(2 * irecl))
            rim1 = ri * (RSHELL**2)
            dx(:) = pl%rh(:, j) - pl%rh(:, i)

            r2 = dot_product(dx(:), dx(:))
            if (r2 < rim1) then
               lkeep(kk) = .false.
               cycle
            end if
            ! Pairs that do not interact stay in the list, so their bodies are still kicked by their other encounter
            ! partners, but exert no force on each other
            call pl%encounter_pair_gm(i, j, Gm_on_i, Gm_on_j, id)
            if ((Gm_on_i == 0.0_DP) .and. (Gm_on_j == 0.0_DP)) cycle
            if (r2 < ri) then
               ris = sqrt(ri)
               r = sqrt(r2)
               rr = (ris - r) / (ris * (1.0_DP - RSHELL))
               fac = (1.0_DP / (r2 * r)) * (1.0_DP - 3.0_DP * (rr * rr) + 2.0_DP * (rr * rr * rr))
            else
               ir3 = 1.0_DP / (r2 * sqrt(r2))
               fac = ir3
            end if
            faci = fac * Gm_on_j
            facj = fac * Gm_on_i
            pl%ah(:, i) = pl%ah(:, i) + facj * dx(:)
            pl%ah(:, j) = pl%ah(:, j) - faci * dx(:)
            ! A force that is not conservative (it does not act equally on both bodies) is also kept on its own, so that
            ! the change in energy and angular momentum it makes can be booked to its ledger entry
            if (id > 0) then
               if (.not. allocated(anc)) then
                  allocate(anc(NDIM, pl%nbody))
                  anc(:,:) = 0.0_DP
                  id_book = id
               end if
               anc(:, i) = anc(:, i) + facj * dx(:)
               anc(:, j) = anc(:, j) - faci * dx(:)
            end if
         end do

         if (allocated(anc)) vb0 = pl%vb(:, 1:pl%nbody)

         do kk = 1_I8B, ngood
            if (.not. lkeep(kk)) cycle
            i = self%index1(good_idx(kk))
            j = self%index2(good_idx(kk))
            pl%vb(:, i) = pl%vb(:, i) + sgn * dt * pl%ah(:, i)
            pl%vb(:, j) = pl%vb(:, j) + sgn * dt * pl%ah(:, j)
            pl%ah(1, i) = 0.0_DP; pl%ah(2, i) = 0.0_DP; pl%ah(3, i) = 0.0_DP
            pl%ah(1, j) = 0.0_DP; pl%ah(2, j) = 0.0_DP; pl%ah(3, j) = 0.0_DP
         end do

         if (allocated(anc)) call book_nonconservative(pl, anc, vb0, id_book)
      end subroutine run_kick_plpl

      subroutine book_nonconservative(pl, anc, vb0, id)
         !! author: David A. Minton
         !!
         !! Books the change in energy and angular momentum made by the non-conservative part of the kick, anc. The kinetic
         !! energy, including that of the central body, whose barycentric velocity is -sum(Gm v) / GMcb, is quadratic in
         !! the velocities, so the share of the kick that anc makes is exactly sum(m (v_mid - w_mid) . dv_nc), with v_mid
         !! the velocity halfway through the kick and w_mid that of the central body (see
         !! swiftest_util_book_ledger_kick_system). Active bodies are taken by their status, as pl%lmask is scratch space
         !! inside the recursion (symba_util_pl_at_level).
         implicit none
         class(symba_pl),          intent(in) :: pl
            !! SyMBA massive body object, after the kick
         real(DP), dimension(:,:), intent(in) :: anc, vb0
            !! Non-conservative part of the accelerations, and barycentric velocities before the kick, $(3, N)$
         integer(I4B),             intent(in) :: id
            !! Ledger entry to book the changes to
         integer(I4B) :: n
         real(DP) :: dE
         real(DP), dimension(NDIM) :: w, dv, dL

         w(:) = 0.0_DP
         do n = 1, pl%nbody
            if (pl%status(n) == INACTIVE) cycle
            w(:) = w(:) - pl%Gmass(n) * 0.5_DP * (vb0(:, n) + pl%vb(:, n))
         end do
         w(:) = w(:) / nbody_system%cb%Gmass
         dE = 0.0_DP
         dL(:) = 0.0_DP
         do n = 1, pl%nbody
            if (pl%status(n) == INACTIVE) cycle
            if (all(anc(:, n) == 0.0_DP)) cycle
            dv(:) = sgn * dt * anc(:, n)
            dE = dE + pl%mass(n) * dot_product(0.5_DP * (vb0(:, n) + pl%vb(:, n)) - w(:), dv(:))
            dL(:) = dL(:) + pl%mass(n) * (pl%rh(:, n) .cross. dv(:))
         end do
         call nbody_system%book_ledger(id, dE=dE, dL=dL)

         return
      end subroutine book_nonconservative

   end subroutine symba_kick_list_plpl


   module subroutine symba_kick_list_pltp(self, nbody_system, dt, irec, sgn, sub, nsub)
      !! author: David A. Minton
      !!
      !! Kick barycentric velocities of ACTIVE test particles within SyMBA recursion.
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_kick.f90
      !! Adapted from Hal Levison's Swift routine symba5_kick.f
      implicit none
      ! Arguments
      class(symba_list_pltp),    intent(in)    :: self
         !! SyMBA pl-tp encounter list object
      class(symba_nbody_system), target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      real(DP),                  intent(in)    :: dt
         !! step size
      integer(I4B),              intent(in)    :: irec
         !! Current recursion level
      integer(I4B),              intent(in)    :: sgn
         !! sign to be applied to acceleration
      integer(I8B), dimension(:), intent(in), optional :: sub
         !! List indices that contain every entry that can take part at this level (default: all of them)
      integer(I8B),              intent(in), optional :: nsub
         !! Valid element count in `sub` (default: size(sub))
      ! Internals
      integer(I8B), parameter   :: NSTACK = 64_I8B
      integer(I4B)              :: i, j, irm1, irecl
      integer(I8B)              :: k, kk, ncand, ngood
      real(DP)                  :: r, rr, ri, ris, rim1, r2, ir3, fac, faci
      real(DP)                  :: dx, dy, dz, sdtx
      logical,      dimension(NSTACK)         :: lkeep_s
      integer(I8B), dimension(NSTACK)         :: good_idx_s
      logical,      dimension(:), allocatable :: lkeep_h
      integer(I8B), dimension(:), allocatable :: good_idx_h
      class(symba_pl), pointer  :: pl
      class(symba_tp), pointer  :: tp

      if (self%nenc == 0) return

      call symba_parts(nbody_system, pl=pl, tp=tp)
      associate(npl => pl%nbody, ntp => tp%nbody, nenc => self%nenc)
         if ((npl == 0) .or. (ntp == 0)) return

         irm1 = irec - 1

         if (sgn < 0) then
            irecl = irec - 1
         else
            irecl = irec
         end if

         ncand = nenc
         if (present(sub)) then
            if (present(nsub)) then
               ncand = nsub
            else
               ncand = size(sub, kind=I8B)
            end if
         end if
         if (ncand == 0_I8B) return

         if (ncand <= NSTACK) then
            call run_kick_pltp(good_idx_s, lkeep_s)
         else
            allocate(good_idx_h(ncand), lkeep_h(ncand))
            call run_kick_pltp(good_idx_h, lkeep_h)
         end if
      end associate

      return

   contains

      subroutine run_kick_pltp(good_idx, lkeep)
         implicit none
         integer(I8B), dimension(:), intent(out) :: good_idx
         logical,      dimension(:), intent(out) :: lkeep

         ngood = 0_I8B
         do kk = 1_I8B, ncand
            k = kk
            if (present(sub)) k = sub(kk)
            j = self%index2(k)
            if (j > 0) tp%lmask(j) = tp%status(j) /= INACTIVE
            if (self%status(k) /= ACTIVE) cycle
            i = self%index1(k)
            if ((i <= 0) .or. (j <= 0)) cycle
            if (tp%status(j) == INACTIVE) cycle
            if ((pl%levelg(i) >= irm1) .and. (tp%levelg(j) >= irm1)) then
               ngood = ngood + 1_I8B
               good_idx(ngood) = k
            end if
         end do
         if (ngood == 0_I8B) return

         do kk = 1_I8B, ngood
            j = self%index2(good_idx(kk))
            tp%ah(1, j) = 0.0_DP; tp%ah(2, j) = 0.0_DP; tp%ah(3, j) = 0.0_DP
         end do

         lkeep(1:ngood) = .true.
         do kk = 1_I8B, ngood
            i = self%index1(good_idx(kk))
            j = self%index2(good_idx(kk))

            ri = pl%shell_radius(i)**2 * (RSHELL**(2 * irecl))
            rim1 = ri * (RSHELL**2)
            dx = tp%rh(1, j) - pl%rh(1, i)
            dy = tp%rh(2, j) - pl%rh(2, i)
            dz = tp%rh(3, j) - pl%rh(3, i)
            r2 = dx * dx + dy * dy + dz * dz
            if (r2 < rim1) then
               lkeep(kk) = .false.
               cycle
            end if
            if (r2 < ri) then
               ris = sqrt(ri)
               r = sqrt(r2)
               rr = (ris - r) / (ris * (1.0_DP - RSHELL))
               fac = (1.0_DP / (r2 * r)) * (1.0_DP - 3.0_DP * (rr * rr) + 2.0_DP * (rr * rr * rr))
            else
               ir3 = 1.0_DP / (r2 * sqrt(r2))
               fac = ir3
            end if
            faci = fac * pl%Gmass(i)

            tp%ah(1, j) = tp%ah(1, j) - faci * dx
            tp%ah(2, j) = tp%ah(2, j) - faci * dy
            tp%ah(3, j) = tp%ah(3, j) - faci * dz
         end do

         sdtx = sgn * dt
         do kk = 1_I8B, ngood
            if (.not. lkeep(kk)) cycle
            j = self%index2(good_idx(kk))
            tp%vb(1, j) = tp%vb(1, j) + sdtx * tp%ah(1, j)
            tp%vb(2, j) = tp%vb(2, j) + sdtx * tp%ah(2, j)
            tp%vb(3, j) = tp%vb(3, j) + sdtx * tp%ah(3, j)
            tp%ah(1, j) = 0.0_DP; tp%ah(2, j) = 0.0_DP; tp%ah(3, j) = 0.0_DP
         end do
      end subroutine run_kick_pltp

   end subroutine symba_kick_list_pltp


end submodule s_symba_kick