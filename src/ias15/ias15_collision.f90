! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ias15) s_ias15_collision
   !! The collisions of IAS15, found after each of its sub-steps and resolved by the collision models that SyMBA uses
   implicit none

contains

   module subroutine ias15_collision_check(self, param, t, dt, lchanged)
      !! author: David A. Minton
      !!
      !! Finds and resolves the collisions of the sub-step that has just ended at time t. The sub-steps of IAS15 grow short
      !! in a close encounter, so the bodies move little in one, and a pair is found colliding as SyMBA finds it (see
      !! collision_check_one): if it touches at the end of the sub-step, or if it passed its closest approach during the
      !! sub-step (approaching at the start and receding at the end, near enough to have touched) on a two-body orbit whose
      !! pericenter is within touching distance. Every pair is found before any body is removed, and the collisions are
      !! then resolved at time t, in this order:
      !!
      !! 1. Bodies that hit the central body, coming closer than param%rmin (or its radius if that is larger), are
      !!    discarded (see swiftest_discard_cb_impact_body).
      !! 2. Test particles that hit a massive body are discarded (see collision_check_pltp and collision_resolve_pltp).
      !! 3. The discarded bodies are removed (see swiftest_discard_system), which books what they carry off.
      !! 4. Collisions between massive bodies are resolved by the collision model, which merges, bounces or fragments them
      !!    (see collision_check_plpl and collision_resolve_plpl).
      !!
      !! A pair that the collision model left overlapping, as it found them, is not found colliding again until it has come
      !! apart.
      implicit none
      ! Arguments
      class(ias15_nbody_system),  target, intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Time at the end of the sub-step
      real(DP),                   intent(in)    :: dt
         !! Length of the sub-step
      logical,                    intent(out)   :: lchanged
         !! A body was removed, added or moved
      ! Internals
      integer(I4B) :: i, j, k, ks, ksj, npl, ntp, nplc, ntpc, nkeep, ncoll
      integer(I8B) :: kk
      real(DP) :: rmin, tsave
      logical :: lcand, lvdotr, lcollision, lcb, lcbshape
      logical,      dimension(:),   allocatable :: lhit_pl, lhit_tp, lv_plc, lv_tpc
      integer(I4B), dimension(:,:), allocatable :: plc, tpc, idcoll

      lchanged = .false.
      npl = self%pl%nbody
      ntp = self%tp%nbody

      associate(cb => self%cb, pl => self%pl, tp => self%tp, xs => self%xs, vs => self%vs)
         ! The pairs left overlapping by a collision are forgotten once they have come apart or are gone
         if (self%noverlap > 0) then
            nkeep = 0
            do k = 1, self%noverlap
               i = findloc(pl%id(1:npl), self%id_overlap(1, k), dim=1)
               j = findloc(pl%id(1:npl), self%id_overlap(2, k), dim=1)
               if ((i == 0) .or. (j == 0)) cycle
               if (norm2(pl%rh(:, i) - pl%rh(:, j)) > pl%radius(i) + pl%radius(j)) cycle
               nkeep = nkeep + 1
               self%id_overlap(:, nkeep) = self%id_overlap(:, k)
            end do
            self%noverlap = nkeep
         end if

         ! 1. The bodies that hit the central body
         lcb = .false.
         allocate(lhit_pl(npl), lhit_tp(ntp))
         lhit_pl(:) = .false.
         lhit_tp(:) = .false.
         if (param%rmin >= 0.0_DP) then
            ! A central body with a shape in use is hit through its shape, or within rmin (COLLISION_GEOMETRY)
            lcbshape = (swiftest_shape_index(self, 0) > 0)
            rmin = max(param%rmin, cb%radius)
            if (lcbshape) rmin = param%rmin
            do i = 1, npl
               if (.not. is_active(pl%status(i), pl%lmask(i))) cycle
               ks = NDIM * (i - 1)
               lhit_pl(i) = hits_cb(pl%rh(:, i), pl%vh(:, i), xs(ks + 1:ks + NDIM), vs(ks + 1:ks + NDIM), &
                                    cb%Gmass + pl%Gmass(i))
               if (lcbshape .and. (.not. lhit_pl(i))) &
                  lhit_pl(i) = swiftest_shape_pair_hit(self, 0, cb%Gmass + pl%Gmass(i), pl%rh(:, i), pl%vh(:, i), 0.0_DP, t, dt)
            end do
            do i = 1, ntp
               if (.not. is_active(tp%status(i), tp%lmask(i))) cycle
               ks = NDIM * (npl + i - 1)
               lhit_tp(i) = hits_cb(tp%rh(:, i), tp%vh(:, i), xs(ks + 1:ks + NDIM), vs(ks + 1:ks + NDIM), cb%Gmass)
               if (lcbshape .and. (.not. lhit_tp(i))) &
                  lhit_tp(i) = swiftest_shape_pair_hit(self, 0, cb%Gmass, tp%rh(:, i), tp%vh(:, i), 0.0_DP, t, dt)
            end do
            lcb = any(lhit_pl(:)) .or. any(lhit_tp(:))
         end if

         ! The candidate pairs: those that touch at the end of the sub-step or passed their closest approach in it
         nplc = 0
         ntpc = 0
         if (param%lclose) then
            allocate(tpc(2, 8), lv_tpc(8), plc(2, 8), lv_plc(8))
            do i = 1, npl
               if (lhit_pl(i) .or. (.not. is_active(pl%status(i), pl%lmask(i)))) cycle
               ks = NDIM * (i - 1)
               do j = 1, ntp
                  if (lhit_tp(j) .or. (.not. is_active(tp%status(j), tp%lmask(j)))) cycle
                  ksj = NDIM * (npl + j - 1)
                  call pair_test(pl%rh(:, i) - tp%rh(:, j), pl%vh(:, i) - tp%vh(:, j), &
                                 xs(ks + 1:ks + NDIM) - xs(ksj + 1:ksj + NDIM), vs(ks + 1:ks + NDIM) - vs(ksj + 1:ksj + NDIM), &
                                 reach(i), lcand, lvdotr)
                  if (lcand) call push(tpc, lv_tpc, ntpc, i, j, lvdotr)
               end do
               do j = i + 1, npl
                  if (lhit_pl(j) .or. (.not. is_active(pl%status(j), pl%lmask(j)))) cycle
                  ksj = NDIM * (j - 1)
                  call pair_test(pl%rh(:, i) - pl%rh(:, j), pl%vh(:, i) - pl%vh(:, j), &
                                 xs(ks + 1:ks + NDIM) - xs(ksj + 1:ksj + NDIM), vs(ks + 1:ks + NDIM) - vs(ksj + 1:ksj + NDIM), &
                                 reach(i) + reach(j), lcand, lvdotr)
                  if (.not. lcand) cycle
                  if (left_overlapping(pl%id(i), pl%id(j))) cycle
                  ! Kept by id: the indices change when the discards are removed
                  call push(plc, lv_plc, nplc, pl%id(i), pl%id(j), lvdotr)
               end do
            end do
         end if

         if ((.not. lcb) .and. (nplc == 0) .and. (ntpc == 0)) return
         lchanged = .true.
         tsave = self%t
         self%t = t

         ! 1. The bodies that hit the central body are discarded at time t
         do i = 1, npl
            if (lhit_pl(i)) call swiftest_discard_cb_impact_body(pl, self, param, i)
         end do
         do i = 1, ntp
            if (lhit_tp(i)) call swiftest_discard_cb_impact_body(tp, self, param, i)
         end do

         ! 2. The test particles that hit a massive body
         if (ntpc > 0) then
            call pl%vh2vb(cb)
            call tp%vh2vb(cb%vb)
            associate(enc => self%pltp_encounter)
               call enc%setup(int(ntpc, kind=I8B))
               do k = 1, ntpc
                  enc%index1(k) = tpc(1, k)
                  enc%index2(k) = tpc(2, k)
                  enc%id1(k) = pl%id(tpc(1, k))
                  enc%id2(k) = tp%id(tpc(2, k))
                  enc%lvdotr(k) = lv_tpc(k)
                  enc%status(k) = ACTIVE
               end do
               select type(enc)
               class is (collision_list_pltp)
                  call enc%collision_check(self, param, t, dt, 0, lcollision)
                  if (lcollision) call enc%resolve_collision(self, param, t, dt, 0)
               end select
               call enc%setup(0_I8B)
            end associate
         end if

         ! 3. The discarded bodies are removed
         if (lcb .or. (ntpc > 0)) call self%discard(param)

         ! 4. The collisions between massive bodies
         npl = pl%nbody
         if ((nplc > 0) .and. (npl > 1)) then
            ! The pairs whose bodies are both still here, by their indices now
            nkeep = 0
            do k = 1, nplc
               i = findloc(pl%id(1:npl), plc(1, k), dim=1)
               j = findloc(pl%id(1:npl), plc(2, k), dim=1)
               if ((i == 0) .or. (j == 0)) cycle
               nkeep = nkeep + 1
               plc(:, nkeep) = [i, j]
               lv_plc(nkeep) = lv_plc(k)
            end do
            if (nkeep > 0) then
               call pl%vh2vb(cb)
               associate(enc => self%plpl_encounter)
                  call enc%setup(int(nkeep, kind=I8B))
                  do k = 1, nkeep
                     enc%index1(k) = plc(1, k)
                     enc%index2(k) = plc(2, k)
                     enc%id1(k) = pl%id(plc(1, k))
                     enc%id2(k) = pl%id(plc(2, k))
                     enc%lvdotr(k) = lv_plc(k)
                     enc%status(k) = ACTIVE
                  end do
                  select type(enc)
                  class is (collision_list_plpl)
                     call enc%collision_check(self, param, t, dt, 0, lcollision)
                     if (lcollision) then
                        ! The pairs that collide. A pair that the collision model leaves overlapping (as it found
                        ! them, which it may do for a hit and run) is remembered, so that it is not found colliding
                        ! again as it comes apart. A pair it moves apart is not: if the bodies fall back together, that
                        ! is a new collision.
                        ncoll = int(self%plpl_collision%nenc, kind=I4B)
                        allocate(idcoll(2, ncoll))
                        do kk = 1_I8B, self%plpl_collision%nenc
                           idcoll(:, kk) = [self%plpl_collision%id1(kk), self%plpl_collision%id2(kk)]
                        end do
                        call enc%resolve_collision(self, param, t, dt, 0)
                        npl = pl%nbody
                        do k = 1, ncoll
                           i = findloc(pl%id(1:npl), idcoll(1, k), dim=1)
                           j = findloc(pl%id(1:npl), idcoll(2, k), dim=1)
                           if ((i == 0) .or. (j == 0)) cycle
                           if (norm2(pl%rh(:, i) - pl%rh(:, j)) <= pl%radius(i) + pl%radius(j)) &
                              call remember_overlapping(idcoll(1, k), idcoll(2, k))
                        end do
                     end if
                  end select
                  call enc%setup(0_I8B)
               end associate
            end if
         end if

         self%t = tsave
      end associate

      return

   contains

      pure function reach(ipl) result(r)
         !! author: David A. Minton
         !!
         !! How far a massive body reaches, for the candidate pairs: the outer radius of its shape if one is in use
         !! (COLLISION_GEOMETRY), which the collision check then tests, or else its radius
         implicit none
         integer(I4B), intent(in) :: ipl !! Index of the massive body
         real(DP)                 :: r   !! Its reach
         integer(I4B) :: ks

         r = self%pl%radius(ipl)
         ks = swiftest_shape_index(self, ipl)
         if (ks > 0) r = max(r, self%shapes(ks)%r_out)
      end function reach


      pure function is_active(status, lmask) result(lactive)
         !! author: David A. Minton
         !!
         !! Whether a body is integrated and has not been discarded
         implicit none
         ! Arguments
         integer(I4B), intent(in) :: status
            !! Status of the body
         logical,      intent(in) :: lmask
            !! Whether the body is integrated
         ! Result
         logical :: lactive
            !! The body is active

         lactive = lmask .and. (status == ACTIVE)

         return
      end function is_active


      pure subroutine pair_test(xr, vr, xrs, vrs, rlim, lcand, lvdotr)
         !! author: David A. Minton
         !!
         !! Whether a pair may have touched during the sub-step, from its relative position and velocity at the end (xr, vr)
         !! and at the start (xrs, vrs): it touches at the end, or it was approaching at the start and is receding at the
         !! end, and was near enough to have touched in between (the tests of collision_check_one, without its two-body
         !! pericenter)
         implicit none
         ! Arguments
         real(DP), dimension(:), intent(in)  :: xr
            !! Relative position at the end of the sub-step
         real(DP), dimension(:), intent(in)  :: vr
            !! Relative velocity at the end of the sub-step
         real(DP), dimension(:), intent(in)  :: xrs
            !! Relative position at the start of the sub-step
         real(DP), dimension(:), intent(in)  :: vrs
            !! Relative velocity at the start of the sub-step
         real(DP),               intent(in)  :: rlim
            !! Distance at which the pair touches
         logical,                intent(out) :: lcand
            !! The pair may have touched
         logical,                intent(out) :: lvdotr
            !! The pair was approaching at the start of the sub-step
         ! Internals
         real(DP) :: r2, rlim2

         r2 = dot_product(xr, xr)
         rlim2 = rlim**2
         lvdotr = dot_product(xrs, vrs) < 0.0_DP
         if (r2 <= rlim2) then
            lcand = .true.
         else
            lcand = lvdotr .and. (dot_product(xr, vr) > 0.0_DP) .and. ((r2 - rlim2) <= dot_product(vr, vr) * dt**2)
         end if

         return
      end subroutine pair_test


      pure function hits_cb(rh, vh, rhs, vhs, Gmtot) result(lhit)
         !! author: David A. Minton
         !!
         !! Whether a body hit the central body during the sub-step: it is closer than rmin at the end, or it passed its
         !! closest approach during the sub-step on a two-body orbit whose pericenter is closer than rmin
         implicit none
         ! Arguments
         real(DP), dimension(:), intent(in) :: rh
            !! Heliocentric position at the end of the sub-step
         real(DP), dimension(:), intent(in) :: vh
            !! Heliocentric velocity at the end of the sub-step
         real(DP), dimension(:), intent(in) :: rhs
            !! Heliocentric position at the start of the sub-step
         real(DP), dimension(:), intent(in) :: vhs
            !! Heliocentric velocity at the start of the sub-step
         real(DP),               intent(in) :: Gmtot
            !! G times the mass of the central body and the body
         ! Result
         logical :: lhit
            !! The body hit the central body
         ! Internals
         real(DP) :: a, e, q
         logical :: lpass, lvdotr

         if (dot_product(rh, rh) < rmin**2) then
            lhit = .true.
            return
         end if
         call pair_test(rh, vh, rhs, vhs, rmin, lpass, lvdotr)
         lhit = .false.
         if (lpass) then
            call swiftest_orbel_xv2aeq(Gmtot, rh(1), rh(2), rh(3), vh(1), vh(2), vh(3), a, e, q)
            lhit = (q < rmin)
         end if

         return
      end function hits_cb


      subroutine push(pairs, lvpairs, n, i1, i2, lv)
         !! author: David A. Minton
         !!
         !! Appends a pair to a list, doubling its space when it is full
         implicit none
         ! Arguments
         integer(I4B), dimension(:,:), allocatable, intent(inout) :: pairs
            !! The pairs
         logical,      dimension(:),   allocatable, intent(inout) :: lvpairs
            !! Whether each pair was approaching at the start of the sub-step
         integer(I4B),                              intent(inout) :: n
            !! Number of pairs in the list
         integer(I4B),                              intent(in)    :: i1, i2
            !! The pair to append
         logical,                                   intent(in)    :: lv
            !! Whether it was approaching at the start of the sub-step
         ! Internals
         integer(I4B), dimension(:,:), allocatable :: tmp
         logical,      dimension(:),   allocatable :: ltmp

         if (n == size(lvpairs)) then
            allocate(tmp(2, 2 * n), ltmp(2 * n))
            tmp(:, 1:n) = pairs(:, 1:n)
            ltmp(1:n) = lvpairs(1:n)
            call move_alloc(tmp, pairs)
            call move_alloc(ltmp, lvpairs)
         end if
         n = n + 1
         pairs(:, n) = [i1, i2]
         lvpairs(n) = lv

         return
      end subroutine push


      pure function left_overlapping(id1, id2) result(lleft)
         !! author: David A. Minton
         !!
         !! Whether a collision left this pair of bodies overlapping
         implicit none
         ! Arguments
         integer(I4B), intent(in) :: id1, id2
            !! Ids of the pair
         ! Result
         logical :: lleft
            !! The pair was left overlapping
         ! Internals
         integer(I4B) :: m

         lleft = .false.
         do m = 1, self%noverlap
            if (((self%id_overlap(1, m) == id1) .and. (self%id_overlap(2, m) == id2)) .or. &
                ((self%id_overlap(1, m) == id2) .and. (self%id_overlap(2, m) == id1))) then
               lleft = .true.
               return
            end if
         end do

         return
      end function left_overlapping


      subroutine remember_overlapping(id1, id2)
         !! author: David A. Minton
         !!
         !! Remembers a pair that a collision left overlapping, so that it is not found colliding again while it overlaps
         implicit none
         ! Arguments
         integer(I4B), intent(in) :: id1, id2
            !! Ids of the pair
         ! Internals
         integer(I4B), dimension(:,:), allocatable :: tmp

         if (left_overlapping(id1, id2)) return
         if (.not. allocated(self%id_overlap)) allocate(self%id_overlap(2, 4))
         if (self%noverlap == size(self%id_overlap, 2)) then
            allocate(tmp(2, 2 * self%noverlap))
            tmp(:, 1:self%noverlap) = self%id_overlap(:, 1:self%noverlap)
            call move_alloc(tmp, self%id_overlap)
         end if
         self%noverlap = self%noverlap + 1
         self%id_overlap(:, self%noverlap) = [id1, id2]

         return
      end subroutine remember_overlapping

   end subroutine ias15_collision_check

end submodule s_ias15_collision
