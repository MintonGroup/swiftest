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


   module subroutine symba_kick_getacch_pl(self, nbody_system, param, t, lbeg)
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
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t      
         !! Current simulation time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step
      ! Internals
      integer(I4B) :: i, j
      integer(I8B) :: k
      real(DP)     :: rx, ry, rz, rji2, rlim, rlim2, irij3, faci, facj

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
      select type(nbody_system)
      class is (symba_nbody_system)
         associate(pl => self, npl => self%nbody, plpl_encounter => nbody_system%plpl_encounter)
            ! Apply kicks to all bodies (including those in the encounter list)
            call helio_kick_getacch_pl(pl, nbody_system, param, t, lbeg)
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
      end select

      return
   end subroutine symba_kick_getacch_pl


   module subroutine symba_kick_getacch_tp(self, nbody_system, param, t, lbeg)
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
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: t      
         !! Current time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step
      ! Internals
      integer(I4B)              :: i, j
      integer(I8B)              :: k
      real(DP)                  :: rjj, fac
      real(DP), dimension(NDIM) :: dx

      if (self%nbody == 0) return
      select type(nbody_system)
      class is (symba_nbody_system)
         associate(tp => self, cb => nbody_system%cb, pl => nbody_system%pl, &
            pltp_encounter => nbody_system%pltp_encounter, npltpenc => nbody_system%pltp_encounter%nenc)
            call helio_kick_getacch_tp(tp, nbody_system, param, t, lbeg)
            ! Remove accelerations from encountering pairs
            do k = 1, npltpenc
               if (pltp_encounter%status(k) /= ACTIVE) cycle
               i = pltp_encounter%index1(k)
               j = pltp_encounter%index2(k)
               if (i <= 0 .or. j <= 0) cycle
               if (tp%lmask(j)) then
                  if (lbeg) then
                     dx(:) = tp%rh(:,j) - pl%rbeg(:,i)
                  else
                     dx(:) = tp%rh(:,j) - pl%rend(:,i)
                  end if
                  rjj = dot_product(dx(:), dx(:))
                  fac = pl%Gmass(i) / (rjj * sqrt(rjj))
                  tp%ah(:,j) = tp%ah(:,j) + fac * dx(:)
               end if
            end do
         end associate
      end select
      return
   end subroutine symba_kick_getacch_tp


   module subroutine symba_kick_list_plpl(self, nbody_system, dt, irec, sgn, sub)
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
      class(symba_nbody_system), intent(inout) :: nbody_system 
         !! SyMBA nbody system object
      real(DP),                  intent(in)    :: dt     
         !! step size
      integer(I4B),              intent(in)    :: irec   
         !! Current recursion level
      integer(I4B),              intent(in)    :: sgn    
         !! sign to be applied to acceleration
      integer(I8B), dimension(:), intent(in), optional :: sub
         !! Ascending list indices that contain every entry that can take part at this level (default: all of them)
      ! Internals
      integer(I4B)              :: i, j, irm1, irecl, id, id_book
      integer(I8B)              :: k, kk, ncand, ngood
      real(DP)                  :: r, rr, ri, ris, rim1, r2, ir3, fac, faci, facj, Gm_on_i, Gm_on_j
      real(DP), dimension(NDIM) :: dx
      logical,      dimension(:), allocatable :: lkeep
      integer(I8B), dimension(:), allocatable :: good_idx
      real(DP),     dimension(:,:), allocatable :: anc, vb0

      if (self%nenc == 0) return

      select type(pl => nbody_system%pl)
      class is (symba_pl)
         associate(npl => pl%nbody, nenc => self%nenc)
            id_book = 0
            if (npl == 0)  return

            irm1 = irec - 1

            if (sgn < 0) then
               irecl = irec - 1
            else
               irecl = irec
            end if

            ! Entries at this level or deeper, in ascending order
            ncand = nenc
            if (present(sub)) ncand = size(sub, kind=I8B)
            allocate(good_idx(max(ncand, 1_I8B)))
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
               pl%ah(:,i) = 0.0_DP
               pl%ah(:,j) = 0.0_DP
            end do

            allocate(lkeep(ngood))
            lkeep(:) = .true.
            do kk = 1_I8B, ngood
               i = self%index1(good_idx(kk))
               j = self%index2(good_idx(kk))
               ri = (pl%shell_radius(i) + pl%shell_radius(j))**2 &
                    * (RSHELL**(2 * irecl))
               rim1 = ri * (RSHELL**2)
               dx(:) = pl%rh(:,j) - pl%rh(:,i)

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
                     allocate(anc(NDIM, npl))
                     anc(:,:) = 0.0_DP
                     id_book = id
                  end if
                  anc(:, i) = anc(:, i) + facj * dx(:)
                  anc(:, j) = anc(:, j) - faci * dx(:)
               end if
            end do

            if (allocated(anc)) vb0 = pl%vb(:, 1:npl)

            do kk = 1_I8B, ngood
               if (.not. lkeep(kk)) cycle
               i = self%index1(good_idx(kk))
               j = self%index2(good_idx(kk))
               pl%vb(:,i) = pl%vb(:,i) + sgn * dt * pl%ah(:,i)
               pl%vb(:,j) = pl%vb(:,j) + sgn * dt * pl%ah(:,j)
               pl%ah(:,i) = 0.0_DP
               pl%ah(:,j) = 0.0_DP
            end do

            if (allocated(anc)) call book_nonconservative(pl, anc, vb0, id_book)
         end associate
      end select
      
      return

   contains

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


   module subroutine symba_kick_list_pltp(self, nbody_system, dt, irec, sgn, sub)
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
      class(symba_nbody_system), intent(inout) :: nbody_system 
         !! SyMBA nbody system object
      real(DP),                  intent(in)    :: dt     
         !! step size
      integer(I4B),              intent(in)    :: irec   
         !! Current recursion level
      integer(I4B),              intent(in)    :: sgn    
         !! sign to be applied to acceleration
      integer(I8B), dimension(:), intent(in), optional :: sub
         !! Ascending list indices that contain every entry that can take part at this level (default: all of them)
      ! Internals
      integer(I4B)              :: i, j, irm1, irecl
      integer(I8B)              :: k, kk, ncand, ngood
      real(DP)                  :: r, rr, ri, ris, rim1, r2, ir3, fac, faci
      real(DP), dimension(NDIM) :: dx
      logical,      dimension(:), allocatable :: lkeep
      integer(I8B), dimension(:), allocatable :: good_idx

      if (self%nenc == 0) return

      select type(pl => nbody_system%pl)
      class is (symba_pl)
      select type(tp => nbody_system%tp)
      class is (symba_tp)
         associate(npl => pl%nbody, ntp => tp%nbody, nenc => self%nenc)
            if ((npl == 0) .or. (ntp == 0)) return

            irm1 = irec - 1

            if (sgn < 0) then
               irecl = irec - 1
            else
               irecl = irec
            end if

            ! Entries at this level or deeper, in ascending order. Only test particles in the list can have changed
            ! status inside the recursion, so only their masks are refreshed.
            ncand = nenc
            if (present(sub)) ncand = size(sub, kind=I8B)
            allocate(good_idx(max(ncand, 1_I8B)))
            ngood = 0_I8B
            do kk = 1_I8B, ncand
               k = kk
               if (present(sub)) k = sub(kk)
               j = self%index2(k)
               if (j > 0) tp%lmask(j) = tp%status(j) /= INACTIVE
               if (self%status(k) /= ACTIVE) cycle
               i = self%index1(k)
               if ((i <= 0) .or. (j <= 0)) cycle
               if ((pl%levelg(i) >= irm1) .and. (tp%levelg(j) >= irm1)) then
                  ngood = ngood + 1_I8B
                  good_idx(ngood) = k
               end if
            end do
            if (ngood == 0_I8B) return

            do kk = 1_I8B, ngood
               j = self%index2(good_idx(kk))
               tp%ah(:,j) = 0.0_DP
            end do

            allocate(lkeep(ngood))
            lkeep(:) = .true.
            do kk = 1_I8B, ngood
               i = self%index1(good_idx(kk))
               j = self%index2(good_idx(kk))

               ri = pl%shell_radius(i)**2 * (RSHELL**(2 * irecl))
               rim1 = ri * (RSHELL**2)
               dx(:) = tp%rh(:,j) - pl%rh(:,i)
               r2 = dot_product(dx(:), dx(:))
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

               tp%ah(:, j) = tp%ah(:, j) - faci * dx(:)
            end do

            do kk = 1_I8B, ngood
               if (.not. lkeep(kk)) cycle
               j = self%index2(good_idx(kk))
               tp%vb(:,j) = tp%vb(:,j) + sgn * dt * tp%ah(:,j)
               tp%ah(:,j) = 0.0_DP
            end do
         end associate
      end select
      end select
      
      return
   end subroutine symba_kick_list_pltp


end submodule s_symba_kick