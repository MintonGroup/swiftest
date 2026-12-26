
! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (collision) s_collision_check
   use swiftest
   use symba, only : symba_pl, symba_tp
contains

   pure elemental subroutine collision_check_one(xr, yr, zr, vxr, vyr, vzr, Gmtot, rlim, dt, lvdotr, lcollision, lclosest)
      !! author: David A. Minton
      !!
      !! Check for a merger between a single pair of particles
      !!
      !! Adapted from David E. Kaufmann's Swifter routines symba_merge_tp.f90 and symba_merge_pl.f90
      !!
      !! Adapted from Hal Levison's Swift routine symba5_merge.f
      implicit none
      ! Arguments
      real(DP), intent(in) :: xr, yr, zr    !! Relative position vector components
      real(DP), intent(in) :: vxr, vyr, vzr !! Relative velocity vector components
      real(DP), intent(in) :: Gmtot         !! Sum of G*mass of colliding bodies
      real(DP), intent(in) :: rlim          !! Collision limit - Typically the sum of the radii of colliding bodies
      real(DP), intent(in) :: dt            !! Step size
      logical,  intent(in) :: lvdotr        !! Logical flag indicating that these two bodies are approaching in the current substep
      logical, intent(out) :: lcollision    !! Logical flag indicating whether these two bodies will collide or not
      logical, intent(out) :: lclosest      !! Logical flag indicating that, while not a collision, this is the closest approach for
                                            !!  this pair of bodies
      ! Internals
      real(DP) :: r2, rlim2, a, e, q, vdotr, tcr2, dt2

      r2 = xr**2 + yr**2 + zr**2
      rlim2 = rlim**2
      lclosest = .false.
      if (r2 <= rlim2) then ! checks if bodies are actively colliding in this time step
         lcollision = .true.
      else ! if they are not actively colliding in  this time step, checks if they are going to collide next time step based on
           ! velocities and q
         lcollision = .false.
         vdotr = xr * vxr + yr * vyr + zr * vzr
         if (lvdotr .and. (vdotr > 0.0_DP)) then
            ! The pair passed its closest approach during this step. It moved at most v dt since then, so it can have been
            ! within rlim only if r**2 <= rlim**2 + (v dt)**2. Swift's test, r <= v dt, misses a grazing pass whose overlap
            ! falls between two checks when the step covers less than rlim.
            tcr2 = (r2 - rlim2) / (vxr**2 + vyr**2 + vzr**2)
            dt2 = dt**2
            if (tcr2 <= dt2) then
               call swiftest_orbel_xv2aeq(Gmtot, xr, yr, zr, vxr, vyr, vzr, a, e, q)
               lcollision = (q < rlim)
            end if
            lclosest = .not. lcollision
         end if
      end if

      return
   end subroutine collision_check_one


   module subroutine collision_check_plpl(self, nbody_system, param, t, dt, irec, lany_collision)
      !! author: David A. Minton
      !!
      !! Check for merger between massive bodies and test particles in SyMBA
      !!
      !! Adapted from David E. Kaufmann's Swifter routine symba_merge.f90 and symba_merge_tp.f90
      !!
      !! Adapted from Hal Levison's Swift routine symba5_merge.f
      implicit none
      ! Arguments
      class(collision_list_plpl), intent(inout) :: self !! SyMBA pl-tp encounter list object
      class(base_nbody_system), target, intent(inout) :: nbody_system  !! SyMBA nbody system object
      class(base_parameters), intent(inout) :: param !! Current run configuration parameters
      real(DP),  intent(in) :: t !! current time
      real(DP), intent(in) :: dt  !! step size
      integer(I4B), intent(in)  :: irec  !! Current recursion level
      logical, intent(out) :: lany_collision !! Returns true if cany pair of encounters resulted in a collision
      ! Internals
      integer(I8B), parameter                   :: NSTACK = 64_I8B
      logical,      dimension(NSTACK)           :: lcol_s, lmask_s
      real(DP),     dimension(NSTACK)           :: rlim_s
      logical,      dimension(:), allocatable   :: lcol_h, lmask_h
      real(DP),     dimension(:), allocatable   :: rlim_h
      integer(I4B)                              :: i, j
      integer(I8B)                              :: k, nenc
      real(DP)                                  :: rlim, Gmtot
      logical                                   :: lany_closest, lany_mask
      class(swiftest_nbody_system), pointer     :: sys

      lany_collision = .false.
      if (self%nenc == 0) return

      call swiftest_parts(nbody_system, sys=sys)
      associate(nbody_system => sys, pl => sys%pl)
         nenc = self%nenc
         if (nenc <= NSTACK) then
            call run_check_plpl(lmask_s, lcol_s, rlim_s)
         else
            allocate(lmask_h(nenc), lcol_h(nenc), rlim_h(nenc))
            call run_check_plpl(lmask_h, lcol_h, rlim_h)
         end if
      end associate
      return

   contains

      subroutine run_check_plpl(lmask, lcollision, rlim_enc)
         implicit none
         logical,  dimension(:), intent(out) :: lmask, lcollision
         real(DP), dimension(:), intent(out) :: rlim_enc

         lany_mask = .false.
         do k = 1_I8B, nenc
            lmask(k) = (self%status(k) == ACTIVE)
         end do
         select type(pl => sys%pl)
         class is (symba_pl)
            do k = 1_I8B, nenc
               if (lmask(k)) lmask(k) = (pl%levelg(self%index1(k)) >= irec)
            end do
         end select
         do k = 1_I8B, nenc
            if (lmask(k)) then
               lany_mask = .true.
               exit
            end if
         end do
         if (.not. lany_mask) return

         lcollision(1:nenc) = .false.
         self%lclosest(1:nenc) = .false.

         ! Collision separation of each pair. The symba_pl hook lets extended types (e.g. LIPAD tracers) collide at a
         ! separation other than the sum of the radii
         select type(pl => sys%pl)
         class is (symba_pl)
            do k = 1_I8B, nenc
               if (lmask(k)) rlim_enc(k) = pl%collision_radius(self%index1(k), self%index2(k))
            end do
         class default
            do k = 1_I8B, nenc
               if (lmask(k)) rlim_enc(k) = sys%pl%radius(self%index1(k)) + sys%pl%radius(self%index2(k))
            end do
         end select

#ifdef DOCONLOC
         ! Scalar locals only: LLVM Flang allocates local arrays on the heap in every iteration
         do concurrent(k = 1_I8B:nenc) shared(self, sys, lmask, dt, lcollision, rlim_enc) local(i, j, rlim, Gmtot)
#else
         do concurrent(k = 1_I8B:nenc)
#endif
            if (lmask(k)) then
               i = self%index1(k)
               j = self%index2(k)
               rlim = rlim_enc(k)
               Gmtot = sys%pl%Gmass(i) + sys%pl%Gmass(j)
               call collision_check_one(sys%pl%rh(1, i) - sys%pl%rh(1, j), sys%pl%rh(2, i) - sys%pl%rh(2, j), &
                                        sys%pl%rh(3, i) - sys%pl%rh(3, j), sys%pl%vb(1, i) - sys%pl%vb(1, j), &
                                        sys%pl%vb(2, i) - sys%pl%vb(2, j), sys%pl%vb(3, i) - sys%pl%vb(3, j), &
                                        Gmtot, rlim, dt, self%lvdotr(k), lcollision(k), self%lclosest(k))
            end if
         end do

         ! A pair in which a body has a shape in use is tested against the shape instead (COLLISION_GEOMETRY)
         if (sys%lshape_collisions) call check_shapes_plpl(lmask, lcollision, rlim_enc)

         lany_collision = any(lcollision(1:nenc))
         lany_closest = (param%lenc_save_closest .and. any(self%lclosest(1:nenc)))

         if (lany_collision .or. lany_closest) then
            call sys%pl%rh2rb(sys%cb) ! Update the central body barycenteric position vector to get us out of DH and into
                                      ! barycentric coordinates
            do k = 1_I8B, nenc
               if (.not.lcollision(k) .and. .not. self%lclosest(k)) cycle
               i = self%index1(k)
               j = self%index2(k)
               self%r1(:, k) = sys%pl%rh(:, i) + sys%cb%rb(:)
               self%v1(:, k) = sys%pl%vb(:, i)
               if (lcollision(k)) then
                  self%status(k) = COLLIDED
                  self%tcollision(k) = t
               end if
               self%r2(:, k) = sys%pl%rh(:, j) + sys%cb%rb(:)
               self%v2(:, k) = sys%pl%vb(:, j)
               if (lcollision(k)) then
                  ! Check to see if either of these bodies has been involved with a collision before, and if so, make this a
                  ! collider pair
                  if (sys%pl%lcollision(i) .or. sys%pl%lcollision(j)) call sys%pl%make_impactors([i, j])

                  ! Set the collision flag for these to bodies to true in case they become involved in another collision later in
                  ! the step
                  sys%pl%lcollision([i, j]) = .true.
                  sys%pl%status([i, j]) = COLLIDED
                  call sys%pl%info(i)%set_value(status="COLLIDED")
                  call sys%pl%info(j)%set_value(status="COLLIDED")
               end if

            end do

            ! Extract the pl-pl encounter list and return the pl-pl collision_list
            call self%extract_collisions(sys, param)
         end if

         ! Take snapshots of pairs of bodies at close approach (but not collision) if requested
         if (lany_closest) call sys%encounter_history%take_snapshot(param, sys, t, "closest")
      end subroutine run_check_plpl


      subroutine check_shapes_plpl(lmask, lcollision, rlim_enc)
         !! The pairs in which a body has a shape in use: the shape, seen from its body, against the other body as a sphere
         !! along their path over the step (swiftest_shape_pair_hit). When both have one, the larger shape (by r_out) is
         !! tested against the smaller body's sphere. That sphere's radius is the pair's collision separation less the
         !! shaped body's radius, so the symba_pl%collision_radius hook still applies to it.
         implicit none
         logical,  dimension(:), intent(in)    :: lmask
         logical,  dimension(:), intent(inout) :: lcollision
         real(DP), dimension(:), intent(in)    :: rlim_enc
         integer(I4B) :: ia, ib, ka, kb
         real(DP) :: rb

         do k = 1_I8B, nenc
            if (.not. lmask(k)) cycle
            i = self%index1(k)
            j = self%index2(k)
            ka = swiftest_shape_index(sys, i)
            kb = swiftest_shape_index(sys, j)
            if ((ka == 0) .and. (kb == 0)) cycle
            ia = i
            ib = j
            if (ka == 0) then
               ia = j
               ib = i
            else if (kb > 0) then
               if (sys%shapes(kb)%r_out > sys%shapes(ka)%r_out) then
                  ia = j
                  ib = i
               end if
            end if
            rb = max(rlim_enc(k) - sys%pl%radius(ia), 0.0_DP)
            lcollision(k) = swiftest_shape_pair_hit(sys, ia, sys%pl%Gmass(i) + sys%pl%Gmass(j), &
                                                    sys%pl%rh(:, ib) - sys%pl%rh(:, ia), sys%pl%vb(:, ib) - sys%pl%vb(:, ia), &
                                                    rb, t, dt)
            if (lcollision(k)) self%lclosest(k) = .false.
         end do
      end subroutine check_shapes_plpl

   end subroutine collision_check_plpl


   module subroutine collision_check_pltp(self, nbody_system, param, t, dt, irec, lany_collision)
      !! author: David A. Minton
      !!
      !! Check for merger between massive bodies and test particles in SyMBA
      !!
      !! Adapted from David E. Kaufmann's Swifter routine symba_merge.f90 and symba_merge_tp.f90
      !!
      !! Adapted from Hal Levison's Swift routine symba5_merge.f
      implicit none
      ! Arguments
      class(collision_list_pltp), intent(inout) :: self  !! SyMBA pl-tp encounter list object
      class(base_nbody_system), target, intent(inout) :: nbody_system !! SyMBA nbody system object
      class(base_parameters), intent(inout) :: param !! Current run configuration parameters
      real(DP), intent(in) :: t !! current time
      real(DP), intent(in) :: dt  !! step size
      integer(I4B), intent(in)  :: irec  !! Current recursion level
      logical, intent(out)  :: lany_collision !! Returns true if cany pair of encounters resulted in a collision
      ! Internals
      integer(I8B), parameter                   :: NSTACK = 64_I8B
      logical,      dimension(NSTACK)           :: lcol_s, lmask_s
      logical,      dimension(:), allocatable   :: lcol_h, lmask_h
      integer(I4B)                              :: i, j
      integer(I8B)                              :: k, nenc
      logical                                   :: lany_closest, lany_mask
      character(len=STRMAX)                     :: timestr, idstri, idstrj, message
      class(swiftest_nbody_system), pointer     :: sys

      lany_collision = .false.
      if (self%nenc == 0) return

      call swiftest_parts(nbody_system, sys=sys)
      nenc = self%nenc
      if (nenc <= NSTACK) then
         call run_check_pltp(lmask_s, lcol_s)
      else
         allocate(lmask_h(nenc), lcol_h(nenc))
         call run_check_pltp(lmask_h, lcol_h)
      end if
      return

   contains

      subroutine run_check_pltp(lmask, lcollision)
         implicit none
         logical, dimension(:), intent(out) :: lmask, lcollision

         lany_mask = .false.
         do k = 1_I8B, nenc
            lmask(k) = (self%status(k) == ACTIVE)
         end do
         select type(pl => sys%pl)
         class is (symba_pl)
            select type(tp => sys%tp)
            class is (symba_tp)
               do k = 1_I8B, nenc
                  if (lmask(k)) lmask(k) = (tp%levelg(self%index2(k)) >= irec)
               end do
            end select
         end select
         do k = 1_I8B, nenc
            if (lmask(k)) then
               lany_mask = .true.
               exit
            end if
         end do
         if (.not. lany_mask) return

         lcollision(1:nenc) = .false.
         self%lclosest(1:nenc) = .false.

#ifdef DOCONLOC
         ! Scalar locals only: LLVM Flang allocates local arrays on the heap in every iteration
         do concurrent(k = 1_I8B:nenc) shared(self, sys, lmask, dt, lcollision) local(i, j)
#else
         do concurrent(k = 1_I8B:nenc)
#endif
            if (lmask(k)) then
               i = self%index1(k)
               j = self%index2(k)
               call collision_check_one(sys%pl%rh(1, i) - sys%tp%rh(1, j), sys%pl%rh(2, i) - sys%tp%rh(2, j), &
                                        sys%pl%rh(3, i) - sys%tp%rh(3, j), sys%pl%vb(1, i) - sys%tp%vb(1, j), &
                                        sys%pl%vb(2, i) - sys%tp%vb(2, j), sys%pl%vb(3, i) - sys%tp%vb(3, j), &
                                        sys%pl%Gmass(i), sys%pl%radius(i), dt, self%lvdotr(k), lcollision(k), &
                                        self%lclosest(k))
            end if
         end do

         ! A massive body with a shape in use is tested by its shape against the test particle as a point
         ! (COLLISION_GEOMETRY)
         if (sys%lshape_collisions) then
            do k = 1_I8B, nenc
               if (.not. lmask(k)) cycle
               i = self%index1(k)
               j = self%index2(k)
               if (swiftest_shape_index(sys, i) == 0) cycle
               lcollision(k) = swiftest_shape_pair_hit(sys, i, sys%pl%Gmass(i), sys%tp%rh(:, j) - sys%pl%rh(:, i), &
                                                       sys%tp%vb(:, j) - sys%pl%vb(:, i), 0.0_DP, t, dt)
               if (lcollision(k)) self%lclosest(k) = .false.
            end do
         end if

         lany_collision = any(lcollision(1:nenc))
         lany_closest = (param%lenc_save_closest .and. any(self%lclosest(1:nenc)))

         if (lany_collision .or. lany_closest) then
            call sys%pl%rh2rb(sys%cb) ! Update the central body barycenteric position vector to get us out of DH and into
                                      ! barycentric coordiantes
            do k = 1_I8B, nenc
               if (.not.lcollision(k) .and. .not. self%lclosest(k)) cycle
               i = self%index1(k)
               j = self%index2(k)
               self%r1(:, k) = sys%pl%rh(:, i) + sys%cb%rb(:)
               self%v1(:, k) = sys%pl%vb(:, i)
               if (lcollision(k)) then
                  self%status(k) = COLLIDED
                  self%tcollision(k) = t
               end if

               self%r2(:, k) = sys%tp%rh(:, j) + sys%cb%rb(:)
               self%v2(:, k) = sys%tp%vb(:, j)
               if (lcollision(k)) then
                  sys%tp%status(j) = DISCARDED_PLR
                  sys%tp%ldiscard(j) = .true.
                  write(idstri, *) sys%pl%id(i)
                  write(idstrj, *) sys%tp%id(j)
                  write(timestr, *) t
                  call sys%tp%info(j)%set_value(status="DISCARDED_PLR", discard_time=t, discard_rh=sys%tp%rh(:, j), &
                                                discard_vh=sys%tp%vh(:, j), discard_body_id=sys%pl%id(i))
                  write(message, *) "Particle " // trim(adjustl(sys%tp%info(j)%name)) // " ("  // trim(adjustl(idstrj)) // ")" &
                        //  " collided with massive body " // trim(adjustl(sys%pl%info(i)%name)) // " (" // trim(adjustl(idstri)) &
                        // ")" //  " at t = " // trim(adjustl(timestr))
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
               end if
            end do

            ! Extract the pl-tp encounter list and return the pl-tp collision_list
            call self%extract_collisions(sys, param)
         end if

         ! Take snapshots of pairs of bodies at close approach (but not collision) if requested
         if (lany_closest) call sys%encounter_history%take_snapshot(param, sys, t, "closest")
      end subroutine run_check_pltp

   end subroutine collision_check_pltp

end submodule s_collision_check