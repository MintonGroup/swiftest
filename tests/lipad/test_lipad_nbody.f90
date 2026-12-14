! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

program test_lipad_nbody
   !! author: David A. Minton
   !!
   !! Unit tests for the LIPAD N-body coupling and disk field, linked against libswiftest:
   !!
   !! 1. lipad_pl%accel_int against a brute-force pairwise sum over the pairs that interact under Swiftest's pair rule
   !!    (swiftest_util_pair_interacts) with GMfull = GMEMBRYO, in which sub-embryo-tracer and tracer-tracer pairs do not
   !!    interact;
   !! 2. that rule against LIPAD's classes, the collision_radius hook, and the potential energy, which must count exactly
   !!    the pairs that interact;
   !! 3. lipad_disk%build: mass conservation, agreement with a direct two-edge evaluation of the orbit fractions, and no
   !!    stale values left behind when the tracers move to a different part of the grid;
   !! 4. lipad_disk%find_isolation against a direct evaluation of the isolation criterion (Levison, Duncan & Thommes 2012,
   !!    Eqs. 12 and 13), summing over the larger size bins explicitly;
   !! 5. the mean flow of the disk field (LIPAD_SHORT_TSTOP): for tracers that all move at the drift velocity of their size
   !!    in the gas and settle at one speed, the cell's mean Stokes number, radial velocity, settling speed, departure from
   !!    circular speed and |z| are those of the tracers, its velocity dispersion is zero, it moves with the gas, and its
   !!    scale height is the mean |z|. Such tracers are deposited at their distance from the axis, not along their
   !!    osculating orbits.
   !!
   !! Exits with a nonzero status if any test fails.
   use swiftest
   use symba, only : symba_cb
   use lipad
   implicit none
   integer(I4B), parameter :: NEMB = 3, NSUB = 4, NTR = 9, NPL = NEMB + NSUB + NTR
   real(DP),     parameter :: GMTINY = 1.0e-9_DP, GMEMBRYO = 1.0e-7_DP
   type(lipad_pl)            :: pl
   type(swiftest_parameters) :: param
   type(lipad_parameters)    :: lparam
   type(lipad_disk)          :: disk
   type(symba_cb)            :: cb
   real(DP) :: pe, pe_symba, pe_ref, pe_excl, pij
   real(DP), dimension(NDIM, NPL) :: ah_ref
   real(DP), dimension(NDIM) :: dx
   real(DP) :: x(3), r2, maxrel, expect, mass_in, mass_dep, frac
   real(DP) :: vk, vphi_d, vr_d, phi, err_flow, z
   real(DP), parameter :: TS_FLOW = 0.02_DP, ETA_FLOW = 3.0e-3_DP, Z_FLOW = 1.0e-3_DP, VZ_FLOW = 2.0e-4_DP
   integer(I4B) :: i, j, ir, is, nfail, seed_size
   integer(I4B), parameter :: NBIN_ISO = 5
   real(DP),     parameter :: GM_ISO = 39.47841760435743_DP
   integer(I4B), allocatable :: seed(:)
   logical :: lexpect

   nfail = 0
   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   seed(:) = 20120914
   call random_seed(put=seed)

   ! ---------------------------------------------------------------------------------------------------------------------
   ! 1. Pairwise accelerations
   ! ---------------------------------------------------------------------------------------------------------------------
   param%GMTINY = GMTINY
   param%lclose = .true.
   param%lmtiny_pl = .true.
   param%lflatten_interactions = .false.
   call pl%setup(NPL, param)
   pl%nbody = NPL
   do i = 1, NPL
      call random_number(x)
      pl%rh(:, i) = 2 * x(:) - 1
      call random_number(x)
      if (i <= NEMB) then
         pl%Gmass(i) = GMEMBRYO * (2 + x(1))
      else if (i <= NEMB + NSUB) then
         pl%Gmass(i) = GMTINY * (2 + 40 * x(1))
      else
         pl%Gmass(i) = GMTINY * (0.1_DP + 0.8_DP * x(1))
      end if
      pl%mass(i) = pl%Gmass(i) ! Units with G = 1
   end do
   ! Bodies must be sorted by decreasing mass, as SyMBA keeps them
   call pl%sort("mass", ascending=.false.)
   pl%radius(1:NPL) = 1.0e-6_DP
   pl%lmtiny(1:NPL) = pl%Gmass(1:NPL) < GMTINY
   pl%nplm = count(.not. pl%lmtiny(1:NPL))
   pl%GMEMBRYO = GMEMBRYO
   pl%status(1:NPL) = ACTIVE
   pl%lmask(1:NPL) = .true.

   ! Brute force reference over the pairs that interact under the pair rule that the rest of Swiftest uses (encounter
   ! forces, escape energy, potential energy, fragments), so that LIPAD's blocked force loops agree with it
   ah_ref(:,:) = 0.0_DP
   do i = 1, NPL
      do j = i + 1, NPL
         if (.not. swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(j), GMTINY, GMEMBRYO)) cycle
         dx(:) = pl%rh(:, j) - pl%rh(:, i)
         r2 = dot_product(dx, dx)
         ah_ref(:, i) = ah_ref(:, i) + pl%Gmass(j) * dx(:) / (r2 * sqrt(r2))
         ah_ref(:, j) = ah_ref(:, j) - pl%Gmass(i) * dx(:) / (r2 * sqrt(r2))
      end do
   end do

   pl%ah(:, 1:NPL) = 0.0_DP
   call pl%accel_int(param)
   maxrel = 0.0_DP
   do i = 1, NPL
      maxrel = max(maxrel, norm2(pl%ah(:, i) - ah_ref(:, i)) / norm2(ah_ref(:, i)))
   end do
   call check("1. accel_int vs brute force with sub-embryo/tracer exclusion, max rel diff", maxrel, 1.0e-12_DP)

   ! With GMEMBRYO = 0 every non-tiny body is a full embryo: the result must equal SyMBA's
   pl%GMEMBRYO = 0.0_DP
   pl%ah(:, 1:NPL) = 0.0_DP
   call pl%accel_int(param)
   ah_ref(:, 1:NPL) = pl%ah(:, 1:NPL)
   pl%ah(:, 1:NPL) = 0.0_DP
   call pl%symba_pl%accel_int(param)
   maxrel = maxval(abs(pl%ah(:, 1:NPL) - ah_ref(:, 1:NPL)))
   call check("1. accel_int with GMEMBRYO = 0 vs SyMBA accel_int, max abs diff", maxrel, 0.0_DP)
   pl%GMEMBRYO = GMEMBRYO

   ! ---------------------------------------------------------------------------------------------------------------------
   ! 2. Pair rule, collision radius and potential energy
   ! ---------------------------------------------------------------------------------------------------------------------
   pl%radius_ps(1:NPL) = 0.0_DP
   pl%radius_ps(pl%nplm+1:NPL) = 1.0e-9_DP
   pl%radius_ps(NPL) = 0.0_DP ! A tracer with no planetesimal radius falls back to its own radius
   j = 0
   do i = 1, NPL
      do is = i + 1, NPL
         ! In LIPAD's terms: a pair interacts unless one body is a tracer and neither is a full embryo
         lexpect = .not. ((pl%lmtiny(i) .or. pl%lmtiny(is)) .and. (max(pl%Gmass(i), pl%Gmass(is)) < GMEMBRYO))
         if (swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(is), GMTINY, GMEMBRYO) .neqv. lexpect) j = j + 1
         expect = coll_radius(i) + coll_radius(is)
         if (pl%collision_radius(i, is) /= expect) j = j + 1
      end do
   end do
   call check("2. pair rule vs LIPAD classes and collision_radius mismatches", real(j, DP), 0.0_DP)

   ! Potential energy: brute force over the interacting pairs, and the excluded remainder
   cb%Gmass = 1.0_DP
   pl%rb(:, 1:NPL) = pl%rh(:, 1:NPL)
   pl%lmask(NPL - 1) = .false. ! An inactive body takes no part
   pe_ref = 0.0_DP
   pe_excl = 0.0_DP
   do i = 1, NPL
      if (.not. pl%lmask(i)) cycle
      pe_ref = pe_ref - cb%Gmass * pl%mass(i) / norm2(pl%rb(:, i))
      do is = i + 1, NPL
         if (.not. pl%lmask(is)) cycle
         pij = -pl%Gmass(i) * pl%mass(is) / norm2(pl%rb(:, i) - pl%rb(:, is))
         if (swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(is), GMTINY, GMEMBRYO)) then
            pe_ref = pe_ref + pij
         else
            pe_excl = pe_excl + pij
         end if
      end do
   end do
   call swiftest_util_get_potential_energy(NPL, pl%lmask, cb%Gmass, pl%Gmass, pl%mass, pl%rb, pe, GMtiny=GMTINY, &
                                           GMfull=GMEMBRYO)
   call check("2. potential energy vs brute force over interacting pairs, rel diff", abs(pe - pe_ref) / abs(pe_ref), &
              1.0e-14_DP)
   ! Every pair counted (GMtiny = 0)
   call swiftest_util_get_potential_energy(NPL, pl%lmask, cb%Gmass, pl%Gmass, pl%mass, pl%rb, pe_symba, GMtiny=0.0_DP)
   ! The difference of two totals dominated by the central body term is only accurate to roundoff in those totals, so it 
   ! is measured relative to the total
   call check("2. all-pairs minus LIPAD potential energy vs excluded pairs, diff / |pe|", &
              abs((pe_symba - pe) - pe_excl) / abs(pe), 1.0e-14_DP)
   pl%lmask(NPL - 1) = .true.

   ! ---------------------------------------------------------------------------------------------------------------------
   ! 3. Disk field
   ! ---------------------------------------------------------------------------------------------------------------------
   lparam%rmin_disk = 0.5_DP
   lparam%rmax_disk = 60.0_DP
   lparam%nbin_r = 1000
   lparam%nbin_s = 30
   lparam%radius_frag_min = 1.0e-11_DP
   lparam%radius_ps_max = 1.0e-5_DP
   call disk%setup(lparam)

   pl%lipad_class(1:NPL) = LIPAD_CLASS_EMBRYO
   allocate(pl%a(NPL), pl%e(NPL), pl%inc(NPL))
   do i = pl%nplm + 1, NPL
      call random_number(x)
      pl%lipad_class(i) = LIPAD_CLASS_TRACER
      pl%a(i) = 0.9_DP + 0.2_DP * x(1)
      pl%e(i) = 0.15_DP * x(2)
      pl%inc(i) = 0.05_DP * x(3)
      pl%radius_ps(i) = 10**(-10 + 4 * x(3))
      pl%mass_ps(i) = pl%mass(i) * 1.0e-3_DP
   end do
   call disk%build(pl)

   mass_in = sum(pl%Gmass(pl%nplm+1:NPL))
   mass_dep = sum(disk%Gmass(:,:))
   call check("3. disk build: relative mass deposit error", abs(mass_dep - mass_in) / mass_in, 1.0e-13_DP)

   ! 4. Isolation criterion, on a field of many planetesimals per tracer (none isolated)
   call check_isolation("4. isolation, dense field", .false.)

   ! Reference deposit with each annulus fraction evaluated directly from both of its edges
   maxrel = 0.0_DP
   do i = pl%nplm + 1, NPL
      is = disk%bin_s(pl%radius_ps(i))
      do ir = 1, disk%nbin_r
         frac = lipad_kernel_orbit_radial_fraction(pl%a(i), pl%e(i), disk%r_edge(ir-1), disk%r_edge(ir))
         disk%Gmass(ir, is) = disk%Gmass(ir, is) - frac * pl%Gmass(i)
      end do
   end do
   maxrel = maxval(abs(disk%Gmass(:,:))) / maxval(pl%Gmass(pl%nplm+1:NPL))
   call check("3. disk build vs direct two-edge orbit fractions, max abs diff / tracer mass", maxrel, 1.0e-13_DP)

   ! Move every tracer far out and to the smallest size bin: nothing may remain where they were
   call disk%build(pl)
   do i = pl%nplm + 1, NPL
      pl%a(i) = 30.0_DP
      pl%radius_ps(i) = 1.0e-11_DP
   end do
   call disk%build(pl)
   expect = 0.0_DP
   do ir = 1, disk%nbin_r
      if (disk%r_center(ir) > 20.0_DP) cycle
      expect = max(expect, maxval(abs(disk%number(ir,:))), maxval(abs(disk%Gmass(ir,:))), maxval(abs(disk%e_rms(ir,:))), &
                   maxval(abs(disk%scale_height(ir,:))), maxval(abs(disk%n0(ir,:))), real(maxval(disk%ntracer(ir,:)), DP))
   end do
   call check("3. disk rebuild after tracers move: largest stale value left behind", expect, 0.0_DP)
   mass_dep = sum(disk%Gmass(:,:))
   call check("3. disk rebuild after tracers move: relative mass deposit error", abs(mass_dep - mass_in) / mass_in, 1.0e-13_DP)

   ! 4. Isolation criterion again, with each tracer a single planetesimal on a circular orbit, 0.5 AU from the next
   ! beyond 30 AU: few and far apart, so the populations are isolated
   do i = pl%nplm + 1, NPL
      pl%mass_ps(i) = pl%mass(i)
      pl%a(i) = 30.0_DP + 0.5_DP * (i - pl%nplm)
      pl%e(i) = 0.0_DP
   end do
   call disk%build(pl)
   call check_isolation("4. isolation, sparse field", .true.)

   ! ---------------------------------------------------------------------------------------------------------------------
   ! 5. Mean flow of the disk field
   ! ---------------------------------------------------------------------------------------------------------------------
   vk = sqrt(GM_ISO)
   call lipad_kernel_gas_drift_velocity(vk, 1.0_DP, ETA_FLOW, TS_FLOW, vphi_d, vr_d)
   do i = pl%nplm + 1, NPL
      phi = 2 * PI * (i - pl%nplm) / real(NPL - pl%nplm, DP)
      pl%a(i) = 1.0_DP
      pl%e(i) = 0.0_DP
      pl%inc(i) = 1.0e-3_DP
      pl%radius_ps(i) = 1.0e-10_DP
      z = Z_FLOW * merge(1.0_DP, -1.0_DP, mod(i, 2) == 0)
      pl%rh(:, i) = [cos(phi), sin(phi), z]
      pl%vh(:, i) = [vr_d * cos(phi) - vphi_d * sin(phi), vr_d * sin(phi) + vphi_d * cos(phi), -sign(VZ_FLOW, z)]
      pl%tstop(i) = TS_FLOW
   end do
   call disk%build(pl, GM_ISO, 1.0_DP)
   ir = disk%bin_r(1.0_DP)
   is = disk%bin_s(1.0e-10_DP)
   err_flow = max(abs(disk%taus_mean(ir, is) / (TS_FLOW * vk) - 1), abs(disk%vr_mean(ir, is) / vr_d - 1), &
                  abs(disk%vz_mean(ir, is) / (-VZ_FLOW) - 1), abs(disk%eta_mean(ir, is) / ((vphi_d - vk) / vk) - 1), &
                  abs(disk%z_mean(ir, is) / Z_FLOW - 1), abs(disk%scale_height(ir, is) / Z_FLOW - 1), &
                  disk%vdisp(ir, is) / abs(vr_d))
   call check("5. mean flow of a cell moving with the gas, max rel error", err_flow, 1.0e-12_DP)
   call check("5. that cell moves with the gas (mismatches)", &
              merge(0.0_DP, 1.0_DP, disk%coupled(ir, is)), 0.0_DP)
   call disk%build(pl, GM_ISO, 0.5_DP * TS_FLOW * vk)
   call check("5. a cell above taus_cut does not move with the gas (mismatches)", merge(1.0_DP, 0.0_DP, disk%coupled(ir, is)), &
              0.0_DP)
   call check("5. and its scale height is r i_rms / sqrt(2), rel error", &
              abs(disk%scale_height(ir, is) / (disk%r_center(ir) * 1.0e-3_DP / sqrt(2.0_DP)) - 1), 1.0e-12_DP)
   ! Give the tracers osculating orbits that cross several annuli: tracers that move with the gas stay in the annulus of
   ! their distance from the axis, while the others are spread along their orbits
   pl%e(pl%nplm + 1:NPL) = 0.05_DP
   call disk%build(pl, GM_ISO, 1.0_DP)
   call check("5. tracers that move with the gas are deposited at their distance from the axis, fraction elsewhere", &
              1 - disk%number(ir, is) / sum(disk%number(:, is)), 1.0e-14_DP)
   call disk%build(pl, GM_ISO, 0.5_DP * TS_FLOW * vk)
   call check("5. the others along their orbits, fraction outside that annulus above 0.1 (mismatches)", &
              merge(0.0_DP, 1.0_DP, 1 - disk%number(ir, is) / sum(disk%number(:, is)) > 0.1_DP), 0.0_DP)

   if (nfail > 0) then
      write(*,'(i0,a)') nfail, " test(s) FAILED"
      error stop 1
   end if
   write(*,'(a)') "All LIPAD N-body tests passed"

contains

   subroutine check_isolation(label, lexpect_iso)
      !! Applies the isolation criterion to the current field and compares it with a direct evaluation that sums N r_g over
      !! each size bin and all larger ones explicitly
      character(*), intent(in) :: label
      logical,      intent(in) :: lexpect_iso
         !! .true. if some cells should be isolated
      real(DP) :: maxrel, expect, dpo, vc, rgsum
      integer(I4B) :: ir, is, k, iu1, iu2, nmismatch, niso

      call disk%find_isolation(GM_ISO, lparam%isolation_ch, NBIN_ISO)
      maxrel = 0.0_DP
      nmismatch = 0
      niso = 0
      do ir = disk%ir_used_lo, disk%ir_used_hi
         iu1 = max(ir - NBIN_ISO / 2, disk%ir_used_lo)
         iu2 = min(ir + NBIN_ISO / 2, disk%ir_used_hi)
         dpo = disk%r_edge(iu2) - disk%r_edge(iu1 - 1)
         vc = sqrt(GM_ISO / disk%r_center(ir))
         do is = disk%is_used_lo, disk%is_used_hi
            if (disk%number(ir, is) <= 0.0_DP) cycle
            rgsum = 0.0_DP
            do k = is, disk%is_used_hi
               if (disk%number(ir, k) <= 0.0_DP) cycle
               rgsum = rgsum + sum(disk%number(iu1:iu2, k)) * (lparam%isolation_ch * disk%r_center(ir) &
                       * (2 * disk%Gmass(ir, k) / disk%number(ir, k) / (3 * GM_ISO))**(1.0_DP / 3) &
                       + sqrt(2.0_DP) * disk%r_center(ir) * disk%e_rms(ir, k))
            end do
            if ((rgsum < dpo) .neqv. disk%liso(ir, is)) nmismatch = nmismatch + 1
            if (disk%liso(ir, is)) niso = niso + 1
            expect = max(dpo / sum(disk%number(iu1:iu2, is)) - sqrt(2.0_DP) * disk%r_center(ir) * disk%e_rms(ir, is), &
                         0.0_DP)
            if (expect > 0.0_DP) maxrel = max(maxrel, abs(disk%bmin_iso(ir, is) - expect) / expect)
         end do
      end do
      call check(label // ": bmin_iso vs direct evaluation, max rel diff", maxrel, 1.0e-12_DP)
      call check(label // ": cells whose isolation flag differs from a direct evaluation", real(nmismatch, DP), 0.0_DP)
      call check(label // ": isolated cells found as expected", merge(0.0_DP, 1.0_DP, (niso > 0) .eqv. lexpect_iso), &
                 0.0_DP)
   end subroutine check_isolation

   subroutine check(label, value, tol)
      !! Prints one result and counts a failure if value exceeds tol
      character(*), intent(in) :: label
      real(DP),     intent(in) :: value, tol
      character(4) :: status

      if (value <= tol) then
         status = "PASS"
      else
         status = "FAIL"
         nfail = nfail + 1
      end if
      write(*,'(a,1x,a,": ",es10.3,"  (tolerance ",es9.2,")")') status, label, value, tol
   end subroutine check

   pure function coll_radius(k) result(r)
      !! Expected collision radius of one body
      integer(I4B), intent(in) :: k
      real(DP) :: r
      if (pl%lmtiny(k) .and. (pl%radius_ps(k) > 0.0_DP)) then
         r = pl%radius_ps(k)
      else
         r = pl%radius(k)
      end if
   end function coll_radius

end program test_lipad_nbody
