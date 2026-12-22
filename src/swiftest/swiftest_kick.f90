! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(swiftest) s_swiftest_kick
   !$ use omp_lib, only: omp_get_num_threads, omp_get_thread_num, omp_in_parallel
   use omp_tuning, only: omp_tuning_nthreads, omp_tuning_max_threads
   implicit none

   integer(I4B), parameter :: TP_TILE_SIZE = 128_I4B
      !! L1-cache-resident Structure-of-Arrays tile length for test particle acceleration kernels
   integer(I8B), parameter :: PAIRS_PER_THREAD = 16384_I8B
      !! Massive body pair kernels: pairs per thread when choosing the team size (see pair_nthreads)

contains
   module subroutine swiftest_kick_getacch_int_pl(self, param)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations of massive bodies
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int.f90
      implicit none
      ! Arguments
      class(swiftest_pl),         intent(inout) :: self
         !! Swiftest massive body object
      class(swiftest_parameters), intent(inout) :: param
         !! Current swiftest run configuration parameters
      ! Internals
#ifdef PROFILE
      type(walltimer), save :: timer
#endif

      if (param%lflatten_interactions) then
         if (param%lclose) then
            call swiftest_kick_getacch_int_all(self%nbody, self%nplpl, self%k_plpl, self%rh, self%Gmass, self%radius, self%ah)
         else
            call swiftest_kick_getacch_int_all(self%nbody, self%nplpl, self%k_plpl, self%rh, self%Gmass, self%ah)
         end if
      else
         if (param%lclose) then
            call swiftest_kick_getacch_int_all(self%nbody, self%nbody, self%rh, self%Gmass, self%radius, self%ah)
         else
            call swiftest_kick_getacch_int_all(self%nbody, self%nbody, self%rh, self%Gmass, self%ah)
         end if
      end if

      return
   end subroutine swiftest_kick_getacch_int_pl


   module subroutine swiftest_kick_getacch_int_tp(self, param, GMpl, rhp, npl)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations of test particles by massive bodies
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int_tp.f90
      implicit none
      ! Arguments
      class(swiftest_tp),         intent(inout) :: self
         !! Swiftest test particle object
      class(swiftest_parameters), intent(inout) :: param
         !! Current swiftest run configuration parameters
      real(DP), dimension(:),     intent(in)    :: GMpl
         !! Massive body masses
      real(DP), dimension(:,:),   intent(in)    :: rhp
         !! Massive body position vectors
      integer(I4B),               intent(in)    :: npl
         !! Number of active massive bodies

      if ((self%nbody == 0) .or. (npl == 0)) return

      call swiftest_kick_getacch_int_all_tp(self%nbody, npl, self%rh, rhp, GMpl, self%lmask, self%ah)

      return
   end subroutine swiftest_kick_getacch_int_tp


   module subroutine swiftest_kick_getacch_int_all_flat_rad_pl(npl, nplpl, k_plpl, r, Gmass, radius, acc)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations for massive bodies, with parallelization.
      !! This is the flattened (single loop) version that uses the k_plpl interaction pair index array.
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int.f90
      implicit none
      integer(I4B),                 intent(in)             :: npl
         !! Number of massive bodies
      integer(I8B),                 intent(in)             :: nplpl
         !! Number of massive body interactions to compute
      integer(I4B), dimension(:,:), intent(in)             :: k_plpl
         !! Array of interaction pair indices (flattened upper triangular matrix)
      real(DP),     dimension(:,:), intent(in)             :: r
         !! Position vector array
      real(DP),     dimension(:),   intent(in)             :: Gmass
         !! Array of massive body G*mass
      real(DP),     dimension(:),   intent(in)             :: radius
         !! Array of massive body radii
      real(DP),     dimension(:,:), intent(inout)          :: acc
         !! Acceleration vector array
      ! Internals
      integer(I8B) :: k
      integer(I4B) :: i, j, nth, nthreads, tid, t, npl_pad
      real(DP)     :: rji2, rlim, rlim2, rx, ry, rz, irij3, faci, facj
      real(DP), dimension(:),   allocatable :: x, y, z, ax, ay, az
      real(DP), dimension(:,:), allocatable :: axt, ayt, azt
      integer(I4B), parameter :: NSMALL = 256
         !! Up to this many bodies, the serial kernel works in fixed-size stack buffers: a small system's step is short
         !! enough that heap allocation is a large part of its cost
      real(DP), dimension(NSMALL) :: xs, ys, zs, axs, ays, azs

      if (npl <= 1_I4B .or. nplpl <= 0_I8B) return


      nth = pair_nthreads(nplpl) ! team size for this kernel's pair count (1: serial)

      if (nth > 1_I4B) then
         allocate(x(npl), y(npl), z(npl))
         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         npl_pad = ((npl + 15_I4B) / 16_I4B) * 16_I4B
         allocate(axt(npl_pad, nth), ayt(npl_pad, nth), azt(npl_pad, nth))
         nthreads = 1_I4B

         !$omp parallel num_threads(nth) default(private) shared(npl, nplpl, nthreads, k_plpl, x, y, z, Gmass, radius, axt, ayt, azt)
         tid = 1_I4B
         !$ tid = omp_get_thread_num() + 1_I4B
         !$omp single
         !$ nthreads = omp_get_num_threads()
         !$omp end single nowait
         axt(1:npl, tid) = 0.0_DP
         ayt(1:npl, tid) = 0.0_DP
         azt(1:npl, tid) = 0.0_DP

         !$omp do schedule(static)
         do k = 1_I8B, nplpl
            i = k_plpl(1, k)
            j = k_plpl(2, k)
            rx = x(j) - x(i)
            ry = y(j) - y(i)
            rz = z(j) - z(i)
            rji2 = rx * rx + ry * ry + rz * rz
            rlim = radius(i) + radius(j)
            rlim2 = rlim * rlim
            if (rji2 > rlim2) then
               irij3 = 1.0_DP / (rji2 * sqrt(rji2))
               faci = Gmass(i) * irij3
               facj = Gmass(j) * irij3
               axt(i, tid) = axt(i, tid) + facj * rx
               ayt(i, tid) = ayt(i, tid) + facj * ry
               azt(i, tid) = azt(i, tid) + facj * rz
               axt(j, tid) = axt(j, tid) - faci * rx
               ayt(j, tid) = ayt(j, tid) - faci * ry
               azt(j, tid) = azt(j, tid) - faci * rz
            end if
         end do
         !$omp end do
         !$omp end parallel

         do t = 1_I4B, nthreads
            do i = 1_I4B, npl
               acc(1, i) = acc(1, i) + axt(i, t)
               acc(2, i) = acc(2, i) + ayt(i, t)
               acc(3, i) = acc(3, i) + azt(i, t)
            end do
         end do
         deallocate(axt, ayt, azt)
         deallocate(x, y, z)
      else if (npl <= NSMALL) then
         call serial_kernel(xs, ys, zs, axs, ays, azs)
      else
         allocate(x(npl), y(npl), z(npl), ax(npl), ay(npl), az(npl))
         call serial_kernel(x, y, z, ax, ay, az)
      end if

      return

   contains

      subroutine serial_kernel(x, y, z, ax, ay, az)
         !! author: David A. Minton
         !!
         !! Serial pair loop on caller-supplied SoA work arrays (at least npl long)
         implicit none
         real(DP), dimension(*), intent(out) :: x, y, z, ax, ay, az
            !! Work arrays for the position and acceleration components
         integer(I8B) :: k
         integer(I4B) :: i, j
         real(DP)     :: rji2, rlim, rlim2, rx, ry, rz, irij3, faci, facj

         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         ax(1:npl) = 0.0_DP
         ay(1:npl) = 0.0_DP
         az(1:npl) = 0.0_DP

         do k = 1_I8B, nplpl
            i = k_plpl(1, k)
            j = k_plpl(2, k)
            rx = x(j) - x(i)
            ry = y(j) - y(i)
            rz = z(j) - z(i)
            rji2 = rx * rx + ry * ry + rz * rz
            rlim = radius(i) + radius(j)
            rlim2 = rlim * rlim
            if (rji2 > rlim2) then
               irij3 = 1.0_DP / (rji2 * sqrt(rji2))
               faci = Gmass(i) * irij3
               facj = Gmass(j) * irij3
               ax(i) = ax(i) + facj * rx
               ay(i) = ay(i) + facj * ry
               az(i) = az(i) + facj * rz
               ax(j) = ax(j) - faci * rx
               ay(j) = ay(j) - faci * ry
               az(j) = az(j) - faci * rz
            end if
         end do

         do i = 1_I4B, npl
            acc(1, i) = acc(1, i) + ax(i)
            acc(2, i) = acc(2, i) + ay(i)
            acc(3, i) = acc(3, i) + az(i)
         end do
      end subroutine serial_kernel

   end subroutine swiftest_kick_getacch_int_all_flat_rad_pl


   module subroutine swiftest_kick_getacch_int_all_flat_norad_pl(npl, nplpl, k_plpl, r, Gmass, acc)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations for massive bodies, with parallelization.
      !! This is the flattened (single loop) version that uses the k_plpl interaction pair index array.
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int.f90
      implicit none
      integer(I4B),                 intent(in)             :: npl
         !! Number of massive bodies
      integer(I8B),                 intent(in)             :: nplpl
         !! Number of massive body interactions to compute
      integer(I4B), dimension(:,:), intent(in)             :: k_plpl
         !! Array of interaction pair indices (flattened upper triangular matrix)
      real(DP),     dimension(:,:), intent(in)             :: r
         !! Position vector array
      real(DP),     dimension(:),   intent(in)             :: Gmass
         !! Array of massive body G*mass
      real(DP),     dimension(:,:), intent(inout)          :: acc
         !! Acceleration vector array
      ! Internals
      integer(I8B) :: k
      integer(I4B) :: i, j, nth, nthreads, tid, t, npl_pad
      real(DP)     :: rji2, rx, ry, rz, irij3, faci, facj
      real(DP), dimension(:),   allocatable :: x, y, z, ax, ay, az
      real(DP), dimension(:,:), allocatable :: axt, ayt, azt
      integer(I4B), parameter :: NSMALL = 256
         !! Up to this many bodies, the serial kernel works in fixed-size stack buffers: a small system's step is short
         !! enough that heap allocation is a large part of its cost
      real(DP), dimension(NSMALL) :: xs, ys, zs, axs, ays, azs

      if (npl <= 1_I4B .or. nplpl <= 0_I8B) return


      nth = pair_nthreads(nplpl) ! team size for this kernel's pair count (1: serial)

      if (nth > 1_I4B) then
         allocate(x(npl), y(npl), z(npl))
         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         npl_pad = ((npl + 15_I4B) / 16_I4B) * 16_I4B
         allocate(axt(npl_pad, nth), ayt(npl_pad, nth), azt(npl_pad, nth))
         nthreads = 1_I4B

         !$omp parallel num_threads(nth) default(private) shared(npl, nplpl, nthreads, k_plpl, x, y, z, Gmass, axt, ayt, azt)
         tid = 1_I4B
         !$ tid = omp_get_thread_num() + 1_I4B
         !$omp single
         !$ nthreads = omp_get_num_threads()
         !$omp end single nowait
         axt(1:npl, tid) = 0.0_DP
         ayt(1:npl, tid) = 0.0_DP
         azt(1:npl, tid) = 0.0_DP

         !$omp do schedule(static)
         do k = 1_I8B, nplpl
            i = k_plpl(1, k)
            j = k_plpl(2, k)
            rx = x(j) - x(i)
            ry = y(j) - y(i)
            rz = z(j) - z(i)
            rji2 = rx * rx + ry * ry + rz * rz
            irij3 = 1.0_DP / (rji2 * sqrt(rji2))
            faci = Gmass(i) * irij3
            facj = Gmass(j) * irij3
            axt(i, tid) = axt(i, tid) + facj * rx
            ayt(i, tid) = ayt(i, tid) + facj * ry
            azt(i, tid) = azt(i, tid) + facj * rz
            axt(j, tid) = axt(j, tid) - faci * rx
            ayt(j, tid) = ayt(j, tid) - faci * ry
            azt(j, tid) = azt(j, tid) - faci * rz
         end do
         !$omp end do
         !$omp end parallel

         do t = 1_I4B, nthreads
            do i = 1_I4B, npl
               acc(1, i) = acc(1, i) + axt(i, t)
               acc(2, i) = acc(2, i) + ayt(i, t)
               acc(3, i) = acc(3, i) + azt(i, t)
            end do
         end do
         deallocate(axt, ayt, azt)
         deallocate(x, y, z)
      else if (npl <= NSMALL) then
         call serial_kernel(xs, ys, zs, axs, ays, azs)
      else
         allocate(x(npl), y(npl), z(npl), ax(npl), ay(npl), az(npl))
         call serial_kernel(x, y, z, ax, ay, az)
      end if

      return

   contains

      subroutine serial_kernel(x, y, z, ax, ay, az)
         !! author: David A. Minton
         !!
         !! Serial pair loop on caller-supplied SoA work arrays (at least npl long)
         implicit none
         real(DP), dimension(*), intent(out) :: x, y, z, ax, ay, az
            !! Work arrays for the position and acceleration components
         integer(I8B) :: k
         integer(I4B) :: i, j
         real(DP)     :: rji2, rx, ry, rz, irij3, faci, facj

         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         ax(1:npl) = 0.0_DP
         ay(1:npl) = 0.0_DP
         az(1:npl) = 0.0_DP

         do k = 1_I8B, nplpl
            i = k_plpl(1, k)
            j = k_plpl(2, k)
            rx = x(j) - x(i)
            ry = y(j) - y(i)
            rz = z(j) - z(i)
            rji2 = rx * rx + ry * ry + rz * rz
            irij3 = 1.0_DP / (rji2 * sqrt(rji2))
            faci = Gmass(i) * irij3
            facj = Gmass(j) * irij3
            ax(i) = ax(i) + facj * rx
            ay(i) = ay(i) + facj * ry
            az(i) = az(i) + facj * rz
            ax(j) = ax(j) - faci * rx
            ay(j) = ay(j) - faci * ry
            az(j) = az(j) - faci * rz
         end do

         do i = 1_I4B, npl
            acc(1, i) = acc(1, i) + ax(i)
            acc(2, i) = acc(2, i) + ay(i)
            acc(3, i) = acc(3, i) + az(i)
         end do
      end subroutine serial_kernel

   end subroutine swiftest_kick_getacch_int_all_flat_norad_pl


   module subroutine swiftest_kick_getacch_int_all_tri_rad_pl(npl, nplm, r, Gmass, radius, acc)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations for massive bodies using
      !! Structure-of-Arrays (SoA) layout, Newton's 3rd Law pair symmetry, branchless SIMD inner loops,
      !! and lock-free thread-private OpenMP accumulation.
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int.f90
      implicit none
      integer(I4B),                 intent(in)             :: npl
         !! Total number of massive bodies
      integer(I4B),                 intent(in)             :: nplm
         !! Number of fully interacting massive bodies
      real(DP),     dimension(:,:), intent(in)             :: r
         !! Position vector array
      real(DP),     dimension(:),   intent(in)             :: Gmass
         !! Array of massive body G*mass
      real(DP),     dimension(:),   intent(in)             :: radius
         !! Array of massive body radii
      real(DP),     dimension(:,:), intent(inout)          :: acc
         !! Acceleration vector array
      ! Internals
      integer(I4B) :: i, j, nth, nthreads, tid, t, npl_pad
      integer(I8B) :: npairs
      real(DP)     :: xi, yi, zi, gmi, radi, axi, ayi, azi
      real(DP)     :: rx, ry, rz, rji2, rlim, rlim2, r2_safe, irij3, faci, facj
      real(DP), dimension(:),   allocatable :: x, y, z, ax, ay, az
      real(DP), dimension(:,:), allocatable :: axt, ayt, azt
      integer(I4B), parameter :: NSMALL = 256
         !! Up to this many bodies, the serial kernel works in fixed-size stack buffers: a small system's step is short
         !! enough that heap allocation is a large part of its cost
      real(DP), dimension(NSMALL) :: xs, ys, zs, axs, ays, azs

      if (npl <= 1_I4B .or. nplm <= 0_I4B) return

      npairs = int(nplm, I8B) * int(npl - nplm, I8B) + int(nplm, I8B) * int(nplm - 1_I4B, I8B) / 2_I8B
      if (npairs <= 0_I8B) return


      nth = pair_nthreads(npairs) ! team size for this kernel's pair count (1: serial)

      if (nth > 1_I4B) then
         allocate(x(npl), y(npl), z(npl))
         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         npl_pad = ((npl + 15_I4B) / 16_I4B) * 16_I4B
         allocate(axt(npl_pad, nth), ayt(npl_pad, nth), azt(npl_pad, nth))
         nthreads = 1_I4B

         !$omp parallel num_threads(nth) default(private) shared(npl, nplm, nthreads, x, y, z, Gmass, radius, axt, ayt, azt)
         tid = 1_I4B
         !$ tid = omp_get_thread_num() + 1_I4B
         !$omp single
         !$ nthreads = omp_get_num_threads()
         !$omp end single nowait
         axt(1:npl, tid) = 0.0_DP
         ayt(1:npl, tid) = 0.0_DP
         azt(1:npl, tid) = 0.0_DP

         !$omp do schedule(static, 1)
         do i = 1_I4B, nplm
            xi = x(i)
            yi = y(i)
            zi = z(i)
            gmi = Gmass(i)
            radi = radius(i)
            axi = 0.0_DP
            ayi = 0.0_DP
            azi = 0.0_DP
            !$omp simd reduction(+:axi,ayi,azi)
            do j = i + 1_I4B, npl
               rx = x(j) - xi
               ry = y(j) - yi
               rz = z(j) - zi
               rji2 = rx * rx + ry * ry + rz * rz
               rlim = radi + radius(j)
               rlim2 = rlim * rlim
               r2_safe = merge(rji2, 1.0_DP, rji2 > rlim2)
               irij3 = merge(1.0_DP / (r2_safe * sqrt(r2_safe)), 0.0_DP, rji2 > rlim2)
               facj = Gmass(j) * irij3
               faci = gmi * irij3
               axi = axi + facj * rx
               ayi = ayi + facj * ry
               azi = azi + facj * rz
               axt(j, tid) = axt(j, tid) - faci * rx
               ayt(j, tid) = ayt(j, tid) - faci * ry
               azt(j, tid) = azt(j, tid) - faci * rz
            end do
            axt(i, tid) = axt(i, tid) + axi
            ayt(i, tid) = ayt(i, tid) + ayi
            azt(i, tid) = azt(i, tid) + azi
         end do
         !$omp end do
         !$omp end parallel

         do t = 1_I4B, nthreads
            do i = 1_I4B, npl
               acc(1, i) = acc(1, i) + axt(i, t)
               acc(2, i) = acc(2, i) + ayt(i, t)
               acc(3, i) = acc(3, i) + azt(i, t)
            end do
         end do
         deallocate(axt, ayt, azt)
         deallocate(x, y, z)
      else if (npl <= NSMALL) then
         call serial_kernel(xs, ys, zs, axs, ays, azs)
      else
         allocate(x(npl), y(npl), z(npl), ax(npl), ay(npl), az(npl))
         call serial_kernel(x, y, z, ax, ay, az)
      end if

      return

   contains

      subroutine serial_kernel(x, y, z, ax, ay, az)
         !! author: David A. Minton
         !!
         !! Serial pair loop on caller-supplied SoA work arrays (at least npl long)
         implicit none
         real(DP), dimension(*), intent(out) :: x, y, z, ax, ay, az
            !! Work arrays for the position and acceleration components
         integer(I4B) :: i, j
         real(DP)     :: xi, yi, zi, gmi, radi, axi, ayi, azi
         real(DP)     :: rx, ry, rz, rji2, rlim, rlim2, r2_safe, irij3, faci, facj

         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         ax(1:npl) = 0.0_DP
         ay(1:npl) = 0.0_DP
         az(1:npl) = 0.0_DP

         do i = 1_I4B, nplm
            xi = x(i)
            yi = y(i)
            zi = z(i)
            gmi = Gmass(i)
            radi = radius(i)
            axi = 0.0_DP
            ayi = 0.0_DP
            azi = 0.0_DP
            !$omp simd reduction(+:axi,ayi,azi)
            do j = i + 1_I4B, npl
               rx = x(j) - xi
               ry = y(j) - yi
               rz = z(j) - zi
               rji2 = rx * rx + ry * ry + rz * rz
               rlim = radi + radius(j)
               rlim2 = rlim * rlim
               r2_safe = merge(rji2, 1.0_DP, rji2 > rlim2)
               irij3 = merge(1.0_DP / (r2_safe * sqrt(r2_safe)), 0.0_DP, rji2 > rlim2)
               facj = Gmass(j) * irij3
               faci = gmi * irij3
               axi = axi + facj * rx
               ayi = ayi + facj * ry
               azi = azi + facj * rz
               ax(j) = ax(j) - faci * rx
               ay(j) = ay(j) - faci * ry
               az(j) = az(j) - faci * rz
            end do
            ax(i) = ax(i) + axi
            ay(i) = ay(i) + ayi
            az(i) = az(i) + azi
         end do

         do i = 1_I4B, npl
            acc(1, i) = acc(1, i) + ax(i)
            acc(2, i) = acc(2, i) + ay(i)
            acc(3, i) = acc(3, i) + az(i)
         end do
      end subroutine serial_kernel

   end subroutine swiftest_kick_getacch_int_all_tri_rad_pl


   module subroutine swiftest_kick_getacch_int_all_tri_norad_pl(npl, nplm, r, Gmass, acc)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations for massive bodies without
      !! minimum-radius cutoff, using Structure-of-Arrays (SoA) layout, Newton's 3rd Law pair
      !! symmetry, SIMD inner loops, and lock-free thread-private OpenMP accumulation.
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int.f90
      implicit none
      integer(I4B),                 intent(in)             :: npl
         !! Total number of massive bodies
      integer(I4B),                 intent(in)             :: nplm
         !! Number of fully interacting massive bodies
      real(DP),     dimension(:,:), intent(in)             :: r
         !! Position vector array
      real(DP),     dimension(:),   intent(in)             :: Gmass
         !! Array of massive body G*mass
      real(DP),     dimension(:,:), intent(inout)          :: acc
         !! Acceleration vector array
      ! Internals
      integer(I4B) :: i, j, nth, nthreads, tid, t, npl_pad
      integer(I8B) :: npairs
      real(DP)     :: xi, yi, zi, gmi, axi, ayi, azi
      real(DP)     :: rx, ry, rz, rji2, irij3, faci, facj
      real(DP), dimension(:),   allocatable :: x, y, z, ax, ay, az
      real(DP), dimension(:,:), allocatable :: axt, ayt, azt
      integer(I4B), parameter :: NSMALL = 256
         !! Up to this many bodies, the serial kernel works in fixed-size stack buffers: a small system's step is short
         !! enough that heap allocation is a large part of its cost
      real(DP), dimension(NSMALL) :: xs, ys, zs, axs, ays, azs

      if (npl <= 1_I4B .or. nplm <= 0_I4B) return

      npairs = int(nplm, I8B) * int(npl - nplm, I8B) + int(nplm, I8B) * int(nplm - 1_I4B, I8B) / 2_I8B
      if (npairs <= 0_I8B) return

      nth = pair_nthreads(npairs) ! team size for this kernel's pair count (1: serial)

      if (nth > 1_I4B) then
         allocate(x(npl), y(npl), z(npl))
         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         npl_pad = ((npl + 15_I4B) / 16_I4B) * 16_I4B
         allocate(axt(npl_pad, nth), ayt(npl_pad, nth), azt(npl_pad, nth))
         nthreads = 1_I4B

         !$omp parallel num_threads(nth) default(private) shared(npl, nplm, nthreads, x, y, z, Gmass, axt, ayt, azt)
         tid = 1_I4B
         !$ tid = omp_get_thread_num() + 1_I4B
         !$omp single
         !$ nthreads = omp_get_num_threads()
         !$omp end single nowait
         axt(1:npl, tid) = 0.0_DP
         ayt(1:npl, tid) = 0.0_DP
         azt(1:npl, tid) = 0.0_DP

         !$omp do schedule(static, 1)
         do i = 1_I4B, nplm
            xi = x(i)
            yi = y(i)
            zi = z(i)
            gmi = Gmass(i)
            axi = 0.0_DP
            ayi = 0.0_DP
            azi = 0.0_DP
            !$omp simd reduction(+:axi,ayi,azi)
            do j = i + 1_I4B, npl
               rx = x(j) - xi
               ry = y(j) - yi
               rz = z(j) - zi
               rji2 = rx * rx + ry * ry + rz * rz
               irij3 = 1.0_DP / (rji2 * sqrt(rji2))
               facj = Gmass(j) * irij3
               faci = gmi * irij3
               axi = axi + facj * rx
               ayi = ayi + facj * ry
               azi = azi + facj * rz
               axt(j, tid) = axt(j, tid) - faci * rx
               ayt(j, tid) = ayt(j, tid) - faci * ry
               azt(j, tid) = azt(j, tid) - faci * rz
            end do
            axt(i, tid) = axt(i, tid) + axi
            ayt(i, tid) = ayt(i, tid) + ayi
            azt(i, tid) = azt(i, tid) + azi
         end do
         !$omp end do
         !$omp end parallel

         do t = 1_I4B, nthreads
            do i = 1_I4B, npl
               acc(1, i) = acc(1, i) + axt(i, t)
               acc(2, i) = acc(2, i) + ayt(i, t)
               acc(3, i) = acc(3, i) + azt(i, t)
            end do
         end do
         deallocate(axt, ayt, azt)
         deallocate(x, y, z)
      else if (npl <= NSMALL) then
         call serial_kernel(xs, ys, zs, axs, ays, azs)
      else
         allocate(x(npl), y(npl), z(npl), ax(npl), ay(npl), az(npl))
         call serial_kernel(x, y, z, ax, ay, az)
      end if

      return

   contains

      subroutine serial_kernel(x, y, z, ax, ay, az)
         !! author: David A. Minton
         !!
         !! Serial pair loop on caller-supplied SoA work arrays (at least npl long)
         implicit none
         real(DP), dimension(*), intent(out) :: x, y, z, ax, ay, az
            !! Work arrays for the position and acceleration components
         integer(I4B) :: i, j
         real(DP)     :: xi, yi, zi, gmi, axi, ayi, azi, rx, ry, rz, rji2, irij3, faci, facj

         do i = 1_I4B, npl
            x(i) = r(1, i)
            y(i) = r(2, i)
            z(i) = r(3, i)
         end do
         ax(1:npl) = 0.0_DP
         ay(1:npl) = 0.0_DP
         az(1:npl) = 0.0_DP

         do i = 1_I4B, nplm
            xi = x(i)
            yi = y(i)
            zi = z(i)
            gmi = Gmass(i)
            axi = 0.0_DP
            ayi = 0.0_DP
            azi = 0.0_DP
            !$omp simd reduction(+:axi,ayi,azi)
            do j = i + 1_I4B, npl
               rx = x(j) - xi
               ry = y(j) - yi
               rz = z(j) - zi
               rji2 = rx * rx + ry * ry + rz * rz
               irij3 = 1.0_DP / (rji2 * sqrt(rji2))
               facj = Gmass(j) * irij3
               faci = gmi * irij3
               axi = axi + facj * rx
               ayi = ayi + facj * ry
               azi = azi + facj * rz
               ax(j) = ax(j) - faci * rx
               ay(j) = ay(j) - faci * ry
               az(j) = az(j) - faci * rz
            end do
            ax(i) = ax(i) + axi
            ay(i) = ay(i) + ayi
            az(i) = az(i) + azi
         end do

         do i = 1_I4B, npl
            acc(1, i) = acc(1, i) + ax(i)
            acc(2, i) = acc(2, i) + ay(i)
            acc(3, i) = acc(3, i) + az(i)
         end do
      end subroutine serial_kernel

   end subroutine swiftest_kick_getacch_int_all_tri_norad_pl


   module subroutine swiftest_kick_getacch_int_all_tp(ntp, npl, rtp, rpl, GMpl, lmask, acc)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations of test particles by massive bodies
      !! using L1-resident Structure-of-Arrays (SoA) tiling, unit-stride SIMD over active test particles,
      !! and lock-free shared writes to disjoint test-particle acceleration tiles.
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int_tp.f90
      implicit none
      integer(I4B),                 intent(in)    :: ntp
         !! Number of test particles
      integer(I4B),                 intent(in)    :: npl
         !! Number of massive bodies
      real(DP),     dimension(:,:), intent(in)    :: rtp
         !! Test particle position vector array
      real(DP),     dimension(:,:), intent(in)    :: rpl
         !! Massive body particle position vector array
      real(DP),     dimension(:),   intent(in)    :: GMpl
         !! Array of massive body G*mass
      logical,      dimension(:),   intent(in)    :: lmask
         !! Logical mask indicating which test particles should be computed
      real(DP),     dimension(:,:), intent(inout) :: acc
         !! Acceleration vector array
      ! Internals
      integer(I4B) :: ibeg, iend, i, j, k, nb, nth
      integer(I8B) :: nwork
      integer(I4B), dimension(TP_TILE_SIZE) :: idx
      real(DP),     dimension(TP_TILE_SIZE) :: tx, ty, tz, ax, ay, az
      real(DP)     :: px, py, pz, gm, rx, ry, rz, rji2, fac

      if (ntp <= 0_I4B .or. npl <= 0_I4B) return

      nwork = int(ntp, I8B) * int(npl, I8B)
      nth = 1_I4B ! team size for this kernel's pair count (1: serial)
      ! Only the unmasked particles cost anything: during RMVS substeps nearly all of them are masked out
      !$ if (nwork > 0_I8B) nth = omp_tuning_nthreads(int(count(lmask(1:ntp)), I8B) * int(npl, I8B))

      if (nth > 1_I4B) then
         !$omp parallel do num_threads(nth) default(private) schedule(static) shared(ntp, npl, rtp, rpl, GMpl, lmask, acc)
         do ibeg = 1_I4B, ntp, TP_TILE_SIZE
            iend = min(ibeg + TP_TILE_SIZE - 1_I4B, ntp)
            nb = 0_I4B
            do i = ibeg, iend
               if (lmask(i)) then
                  nb = nb + 1_I4B
                  idx(nb) = i
                  tx(nb) = rtp(1, i)
                  ty(nb) = rtp(2, i)
                  tz(nb) = rtp(3, i)
                  ax(nb) = 0.0_DP
                  ay(nb) = 0.0_DP
                  az(nb) = 0.0_DP
               end if
            end do
            if (nb == 0_I4B) cycle

            do j = 1_I4B, npl
               px = rpl(1, j)
               py = rpl(2, j)
               pz = rpl(3, j)
               gm = GMpl(j)
               !$omp simd
               do k = 1_I4B, nb
                  rx = tx(k) - px
                  ry = ty(k) - py
                  rz = tz(k) - pz
                  rji2 = rx * rx + ry * ry + rz * rz
                  fac = gm / (rji2 * sqrt(rji2))
                  ax(k) = ax(k) - fac * rx
                  ay(k) = ay(k) - fac * ry
                  az(k) = az(k) - fac * rz
               end do
            end do

            do k = 1_I4B, nb
               i = idx(k)
               acc(1, i) = acc(1, i) + ax(k)
               acc(2, i) = acc(2, i) + ay(k)
               acc(3, i) = acc(3, i) + az(k)
            end do
         end do
         !$omp end parallel do
      else
         do ibeg = 1_I4B, ntp, TP_TILE_SIZE
            iend = min(ibeg + TP_TILE_SIZE - 1_I4B, ntp)
            nb = 0_I4B
            do i = ibeg, iend
               if (lmask(i)) then
                  nb = nb + 1_I4B
                  idx(nb) = i
                  tx(nb) = rtp(1, i)
                  ty(nb) = rtp(2, i)
                  tz(nb) = rtp(3, i)
                  ax(nb) = 0.0_DP
                  ay(nb) = 0.0_DP
                  az(nb) = 0.0_DP
               end if
            end do
            if (nb == 0_I4B) cycle

            do j = 1_I4B, npl
               px = rpl(1, j)
               py = rpl(2, j)
               pz = rpl(3, j)
               gm = GMpl(j)
               !$omp simd
               do k = 1_I4B, nb
                  rx = tx(k) - px
                  ry = ty(k) - py
                  rz = tz(k) - pz
                  rji2 = rx * rx + ry * ry + rz * rz
                  fac = gm / (rji2 * sqrt(rji2))
                  ax(k) = ax(k) - fac * rx
                  ay(k) = ay(k) - fac * ry
                  az(k) = az(k) - fac * rz
               end do
            end do

            do k = 1_I4B, nb
               i = idx(k)
               acc(1, i) = acc(1, i) + ax(k)
               acc(2, i) = acc(2, i) + ay(k)
               acc(3, i) = acc(3, i) + az(k)
            end do
         end do
      end if

      return
   end subroutine swiftest_kick_getacch_int_all_tp


   pure module subroutine swiftest_kick_getacch_int_one_pl(rji2, xr, yr, zr, Gmi, Gmj, axi, ayi, azi, axj, ayj, azj)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations for a single pair of massive bodies
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int.f90
      implicit none
      real(DP), intent(in)  :: rji2
         !! Square of distance between the two bodies
      real(DP), intent(in)  :: xr, yr, zr
         !! Distances between the two bodies in x, y, and z directions
      real(DP), intent(in)  :: Gmi
         !! G*mass of body i
      real(DP), intent(in)  :: Gmj
         !! G*mass of body j
      real(DP), intent(inout) :: axi, ayi, azi
         !! Acceleration vector components of body i
      real(DP), intent(inout) :: axj, ayj, azj
         !! Acceleration vector components of body j
      ! Internals
      real(DP) :: faci, facj, irij3

      irij3 = 1.0_DP / (rji2 * sqrt(rji2))
      faci = Gmi * irij3
      facj = Gmj * irij3
      axi = axi + facj * xr
      ayi = ayi + facj * yr
      azi = azi + facj * zr
      axj = axj - faci * xr
      ayj = ayj - faci * yr
      azj = azj - faci * zr

      return
   end subroutine swiftest_kick_getacch_int_one_pl


   pure module subroutine swiftest_kick_getacch_int_one_tp(rji2, xr, yr, zr, GMpl, ax, ay, az)
      !! author: David A. Minton
      !!
      !! Compute direct cross (third) term heliocentric accelerations of a single test particle massive body pair.
      !!
      !! Adapted from Hal Levison's Swift routine getacch_ah3_tp.f
      !! Adapted from David E. Kaufmann's Swifter routine whm_kick_getacch_ah3.f90 and helio_kick_getacch_int_tp.f90
      implicit none
      real(DP), intent(in)  :: rji2
         !! Square of distance between the test particle and massive body
      real(DP), intent(in)  :: xr, yr, zr
         !! Distances between the two bodies in x, y, and z directions
      real(DP), intent(in)  :: Gmpl
         !! G*mass of massive body
      real(DP), intent(inout) :: ax, ay, az
         !! Acceleration vector components of test particle
      ! Internals
      real(DP) :: fac

      fac = GMpl / (rji2 * sqrt(rji2))
      ax = ax - fac * xr
      ay = ay - fac * yr
      az = az - fac * zr

      return
   end subroutine swiftest_kick_getacch_int_one_tp


   function pair_nthreads(npairs) result(nt)
      !! author: David A. Minton
      !!
      !! Team size for a massive body pair kernel. These kernels give each thread its own acceleration buffer and add the
      !! buffers in thread order, so the team size sets the summation order and so the last bits of the accelerations.
      !! It therefore depends only on the pair count and the thread limit (OMP_NUM_THREADS), never on timing as
      !! omp_tuning_nthreads does: a run gives the same result every time it is run with the same OMP_NUM_THREADS. It is
      !! 1 or the full team, never a size in between, so the thread pool keeps one size (see omp_tuning_nthreads).
      implicit none
      integer(I8B), intent(in) :: npairs
         !! Number of pairs the kernel computes
      integer(I4B)             :: nt
         !! Number of threads to use (1: serial)

      nt = 1_I4B
      !$ if (omp_in_parallel()) return
      ! Serial, or the full team once there is work for two threads; never a size in between (see omp_tuning_nthreads)
      !$ if (npairs >= 2_I8B * PAIRS_PER_THREAD) nt = omp_tuning_max_threads()

      return
   end function pair_nthreads

   module subroutine swiftest_kick_accel_total_system(self, param, t, acb, lvelocity)
      !! author: David A. Minton
      !!
      !! The total acceleration of every body at time t, from the bodies' current positions and velocities, for an
      !! integrator that is not built on a Kepler drift (one that integrates the equations of motion directly). The kicks of
      !! the splitting integrators compute only what their drift leaves out; this computes everything, from the same force
      !! routines. The accelerations of the massive bodies and test particles relative to the central body go to pl%ah and
      !! tp%ah:
      !!
      !! \[ \ddot{\mathbf r}_i = -\frac{G M_0 \mathbf r_i}{r_i^3}
      !!       + \sum_{j \ne i} \frac{G m_j (\mathbf r_j - \mathbf r_i)}{|\mathbf r_j - \mathbf r_i|^3}
      !!       - \sum_j \frac{G m_j \mathbf r_j}{r_j^3} + \ldots, \]
      !!
      !! with the central body's Kepler term, the pairwise gravity of the massive bodies, and the indirect term (the
      !! acceleration of the central body that they cause, with the opposite sign), then the central body's non-spherical
      !! field and the reflex of its figure, general relativity (Quinn et al. 1991, for true velocities), the Yarkovsky
      !! force, the external perturbers' tidal acceleration and user-defined forces, as the run enables them. The central
      !! body's field is turned to its rotation phase at t (swiftest_drift_cb_rotphase_at). acb, if asked for, is the
      !! acceleration of the central body relative to the barycenter, \( -\sum_i G m_i \ddot{\mathbf r}_i / G M \), so a
      !! body's barycentric acceleration is its ah + acb.
      !!
      !! Everything is taken from the bodies' current state, never from the positions kept at the ends of a step for the
      !! splitting integrators, so this can be called at any time. The bodies' velocities must be true velocities, not the
      !! pseudovelocities that the splitting integrators carry with general relativity. Tides and the evolution of the
      !! bodies' spins are not forces on the orbits here: the shared step (swiftest_step_system) applies them.
      !!
      !! With lvelocity = .false., the forces that depend on the velocities (general relativity and the Yarkovsky force)
      !! are left out, for an integrator that solves for them itself (see swiftest_kick_accel_velocity_system).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the bodies' current positions and velocities
      real(DP), dimension(NDIM),    intent(out),  optional :: acb
         !! Acceleration of the central body relative to the system's barycenter
      logical,                      intent(in),   optional :: lvelocity
         !! Include the forces that depend on the velocities (default .true.)
      ! Internals
      integer(I4B)              :: i
      real(DP)                  :: r2, GMtot
      logical                   :: lvel
      real(DP), dimension(NDIM) :: aind, aoblcb

      associate(cb => self%cb, pl => self%pl, tp => self%tp, npl => self%pl%nbody, ntp => self%tp%nbody)
         ! The indirect term: the central body is pulled by every massive body
         aind(:) = 0.0_DP
         do i = 1, npl
            if (.not. pl%lmask(i)) cycle
            r2 = dot_product(pl%rh(:, i), pl%rh(:, i))
            aind(:) = aind(:) - pl%Gmass(i) / (r2 * sqrt(r2)) * pl%rh(:, i)
         end do

         cb%aobl(:) = 0.0_DP
         if (npl > 0) then
            ! The Kepler term with the central body's mass alone: the indirect term above includes the body itself, which
            ! makes up the rest of G(M0 + m_i)
            do i = 1, npl
               if (pl%lmask(i)) then
                  r2 = dot_product(pl%rh(:, i), pl%rh(:, i))
                  pl%ah(:, i) = -cb%Gmass / (r2 * sqrt(r2)) * pl%rh(:, i) + aind(:)
               else
                  pl%ah(:, i) = 0.0_DP
               end if
            end do
            call pl%accel_int(param)
            ! The bodies' field accelerations, less the central body's reflex (cb%aobl)
            if (param%lnon_spherical_cb) call pl%accel_non_spherical_cb(self, t)
            ! Radiation, the user-defined force and the external perturbers
            call swiftest_kick_accel_extra_pl(pl, self, param, t, lbary=.false.)
         end if
         ! The reflex of the central body's figure, from the massive bodies just above
         aoblcb(:) = cb%aobl(:)

         if (ntp > 0) then
            do i = 1, ntp
               if (tp%lmask(i)) then
                  r2 = dot_product(tp%rh(:, i), tp%rh(:, i))
                  tp%ah(:, i) = -cb%Gmass / (r2 * sqrt(r2)) * tp%rh(:, i) + aind(:)
               else
                  tp%ah(:, i) = 0.0_DP
               end if
            end do
            if (npl > 0) call tp%accel_int(param, pl%Gmass(1:npl), pl%rh(:, 1:npl), npl)
            if (param%lnon_spherical_cb) then
               ! Without the reflex here, which this subtracts itself: the one the test particle kicks would look up is
               ! kept for the ends of a splitting step
               call tp%accel_non_spherical_cb(self, t, lreflex=.false.)
               if (npl > 0) then
                  do i = 1, ntp
                     if (tp%lmask(i)) tp%ah(:, i) = tp%ah(:, i) - aoblcb(:)
                  end do
               end if
            end if
            if (param%lextra_force) call tp%accel_user(self, param, t)
            if (param%lext_pert .and. allocated(self%ext_pert)) then
               if (param%lnon_spherical_cb) then
                  call swiftest_ext_pert_acc(self%ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, ntp, tp%rh, tp%lmask, &
                                             tp%ah, .false., cb=cb)
               else
                  call swiftest_ext_pert_acc(self%ext_pert, t, cb%Gmass, npl, pl%Gmass, pl%rh, ntp, tp%rh, tp%lmask, &
                                             tp%ah, .false.)
               end if
            end if
         end if
         cb%aobl(:) = aoblcb(:)

         lvel = .true.
         if (present(lvelocity)) lvel = lvelocity
         if (lvel) call self%accel_velocity(param, t)

         if (present(acb)) then
            acb(:) = 0.0_DP
            GMtot = cb%Gmass
            do i = 1, npl
               if (.not. pl%lmask(i)) cycle
               acb(:) = acb(:) - pl%Gmass(i) * pl%ah(:, i)
               GMtot = GMtot + pl%Gmass(i)
            end do
            acb(:) = acb(:) / GMtot
         end if
      end associate

      return
   end subroutine swiftest_kick_accel_total_system


   module subroutine swiftest_kick_accel_yarkovsky_pl(pl, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! Adds the Yarkovsky acceleration of the massive bodies to pl%ah, from their heliocentric positions and velocities (see
      !! swiftest_yarkovsky_accel). It is recorded on its own, so that the kick can book the work it does into the energy
      !! ledger (see swiftest_util_book_ledger_kick_system). Only the integrators that are not symplectic use this; the
      !! symplectic ones apply the force apart from their kicks (swiftest_radiation_velocity_step_pl).
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: pl
         !! Swiftest massive body object (nbody_system%pl)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the positions

      if (param%lenergy) call nbody_system%begin_ledger_accel(pl)
      call swiftest_yarkovsky_accel(nbody_system, param, t, pl%nbody, pl%lmask, pl%mass, pl%radius, pl%rh, pl%vh, pl%rot, &
                                    pl%emissivity, pl%gamma, pl%heat_capacity, pl%albedo, pl%rot_k, pl%rh, pl%vh, &
                                    pl%thermal, pl%ah)
      if (param%lenergy) then
         if (nbody_system%ledger_id_yarkovsky == 0) nbody_system%ledger_id_yarkovsky = nbody_system%get_ledger_id("yarkovsky")
         call nbody_system%end_ledger_accel(pl, nbody_system%ledger_id_yarkovsky)
      end if

      return
   end subroutine swiftest_kick_accel_yarkovsky_pl


   module subroutine swiftest_kick_accel_yarkovsky_tp(tp, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! Adds the Yarkovsky acceleration of the test particles that have physical properties to tp%ah, from their
      !! heliocentric positions and velocities (see swiftest_yarkovsky_accel). A test particle's mass, which the force acts
      !! on, is 4/3 pi density radius**3. Only the integrators that are not symplectic use this; the symplectic ones apply
      !! the force apart from their kicks (swiftest_radiation_velocity_step_tp).
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: tp
         !! Swiftest test particle object (nbody_system%tp)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the positions
      ! Internals
      integer(I4B) :: i, ntp, npl
      real(DP), dimension(:), allocatable :: mass
      real(DP), dimension(:,:), pointer :: rpl
      real(DP), dimension(:,:), allocatable :: vhpl
      real(DP), dimension(NDIM, 0), target :: rnone

      ntp = tp%nbody
      if ((ntp == 0) .or. (.not. param%ltp_physical)) return
      if (.not. allocated(tp%radius)) return
      allocate(mass(ntp))
      do i = 1, ntp
         mass(i) = 0.0_DP
         if (tp%density(i) > 0.0_DP) mass(i) = tp%density(i) * 4 * PI / 3 * tp%radius(i)**3
      end do
      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      if (npl > 0) then
         rpl => nbody_system%pl%r_at(t)
         allocate(vhpl, source=nbody_system%pl%vh(:, 1:npl))
      else
         rpl => rnone
         allocate(vhpl(NDIM, 0))
      end if
      call swiftest_yarkovsky_accel(nbody_system, param, t, ntp, tp%lmask, mass, tp%radius, tp%rh, tp%vh, tp%rot, &
                                    tp%emissivity, tp%gamma, tp%heat_capacity, tp%albedo, tp%rot_k, rpl, vhpl, &
                                    tp%thermal, tp%ah)

      return
   end subroutine swiftest_kick_accel_yarkovsky_tp


   module subroutine swiftest_kick_accel_extra_pl(pl, nbody_system, param, t, lbary)
      !! author: David A. Minton
      !!
      !! Adds to pl%ah the accelerations of the massive bodies from the user-defined force and the external perturbers, in
      !! that order. Radiation is added with the forces that depend on the velocities (swiftest_kick_accel_radiation_pl). The user-defined force is recorded on its own, so that the kick can book the work it does
      !! into the energy ledger (see swiftest_util_book_ledger_kick_system).
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: pl
         !! Swiftest massive body object (nbody_system%pl)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      logical,                      intent(in)    :: lbary
         !! The integrator kicks barycentric velocities (passed to the external perturbers)

      if (param%lextra_force) then
         if (param%lenergy) call nbody_system%begin_ledger_accel(pl)
         call pl%accel_user(nbody_system, param, t)
         if (param%lenergy) then
            if (nbody_system%ledger_id_user_force == 0) &
               nbody_system%ledger_id_user_force = nbody_system%get_ledger_id("user_force")
            call nbody_system%end_ledger_accel(pl, nbody_system%ledger_id_user_force)
         end if
      end if
      if (param%lext_pert) call swiftest_ext_pert_accel_pl(nbody_system, param, t, lbary=lbary)

      return
   end subroutine swiftest_kick_accel_extra_pl


   module subroutine swiftest_kick_accel_extra_tp(tp, nbody_system, param, t, lbary)
      !! author: David A. Minton
      !!
      !! Adds to tp%ah the accelerations of the test particles from radiation pressure, the user-defined force and the
      !! external perturbers, in that order. The symplectic integrators that call this apply the Poynting-Robertson drag
      !! on its own (swiftest_radiation_velocity_step_tp).
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: tp
         !! Swiftest test particle object (nbody_system%tp)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      logical,                      intent(in)    :: lbary
         !! The integrator kicks barycentric velocities (passed to the external perturbers)

      if (param%lradiation) call swiftest_radiation_getacch_tp(tp, nbody_system, param, t, lbary, ldrag=.false.)
      if (param%lextra_force) call tp%accel_user(nbody_system, param, t)
      if (param%lext_pert) call swiftest_ext_pert_accel_tp(nbody_system, param, t, lbary=lbary)

      return
   end subroutine swiftest_kick_accel_extra_tp


   module subroutine swiftest_kick_accel_radiation_pl(pl, nbody_system, param, t, lbary, ldrag)
      !! author: David A. Minton
      !!
      !! Adds the radiation pressure and Poynting-Robertson drag on the massive bodies to pl%ah (see
      !! swiftest_radiation_getacch_pl). It is recorded on its own, so that the kick can book the work it does into the energy
      !! ledger (see swiftest_util_book_ledger_kick_system).
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: pl
         !! Swiftest massive body object (nbody_system%pl)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      logical,                      intent(in)    :: lbary
         !! The integrator carries barycentric velocities
      logical,                      intent(in)    :: ldrag
         !! Include the Poynting-Robertson drag

      if (param%lenergy) call nbody_system%begin_ledger_accel(pl)
      call swiftest_radiation_getacch_pl(pl, nbody_system, param, t, lbary, ldrag)
      if (param%lenergy) then
         if (nbody_system%ledger_id_radiation == 0) nbody_system%ledger_id_radiation = nbody_system%get_ledger_id("radiation")
         call nbody_system%end_ledger_accel(pl, nbody_system%ledger_id_radiation)
      end if

      return
   end subroutine swiftest_kick_accel_radiation_pl


   module subroutine swiftest_kick_accel_velocity_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Adds to pl%ah and tp%ah the accelerations that depend on the bodies' velocities: general relativity (Quinn et al.
      !! 1991, for true velocities, not pseudovelocities), the Yarkovsky force, and Poynting-Robertson drag with the radiation
      !! pressure that comes with it, and for the test particles the migration drag and the damping of the random part of
      !! their orbits. Each depends only on the body's own position and velocity (the annuli's mean orbits are held between
      !! their updates), so an integrator can evaluate them again at other velocities, as an implicit kick does,
      !! without recomputing the rest of the accelerations (see swiftest_kick_accel_total_system).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the bodies' current positions and velocities
      ! Internals
      integer(I4B) :: i
      real(DP), dimension(:,:,:), allocatable :: dmat
      real(DP), dimension(:,:),   allocatable :: dvec
      logical,  dimension(:),     allocatable :: ldamped

      associate(pl => self%pl, tp => self%tp, npl => self%pl%nbody, ntp => self%tp%nbody)
         if (npl > 0) then
            if (param%lgr) then
               call swiftest_gr_kick_getaccb_ns_body(pl, self, param)
               do i = 1, npl
                  if (pl%lmask(i)) pl%ah(:, i) = pl%ah(:, i) + pl%agr(:, i)
               end do
            end if
            if (param%lyarkovsky) call swiftest_kick_accel_yarkovsky_pl(pl, self, param, t)
            if (param%lradiation) call swiftest_kick_accel_radiation_pl(pl, self, param, t, lbary=.false., ldrag=.true.)
         end if
         if ((ntp > 0) .and. param%lgr) then
            call swiftest_gr_kick_getaccb_ns_body(tp, self, param)
            do i = 1, ntp
               if (tp%lmask(i)) tp%ah(:, i) = tp%ah(:, i) + tp%agr(:, i)
            end do
         end if
         if ((ntp > 0) .and. param%lradiation) call swiftest_radiation_getacch_tp(tp, self, param, t, lbary=.false., &
                                                                                  ldrag=.true.)
         if ((ntp > 0) .and. param%lyarkovsky) call swiftest_kick_accel_yarkovsky_tp(tp, self, param, t)
         ! The migration drag of the test particles that have a migration timescale
         if ((ntp > 0) .and. param%ltp_migration) then
            if (allocated(tp%tau_a)) then
               do i = 1, ntp
                  if (tp%lmask(i) .and. (tp%tau_a(i) /= 0.0_DP)) tp%ah(:, i) = tp%ah(:, i) - tp%vh(:, i) / (2 * tp%tau_a(i))
               end do
            end if
         end if
         ! The damping of the random part of the orbits, relative to the mean orbits of the annuli: a drag -D v + d
         if ((ntp > 0) .and. param%ltp_damping) then
            allocate(dmat(NDIM, NDIM, ntp), dvec(NDIM, ntp), ldamped(ntp))
            dmat(:, :, :) = 0.0_DP
            dvec(:, :) = 0.0_DP
            call swiftest_damping_matrix(self, param, ntp, tp%lmask, tp%rh, tp%vh, dmat, dvec, ldamped)
            do i = 1, ntp
               if (ldamped(i)) tp%ah(:, i) = tp%ah(:, i) - matmul(dmat(:, :, i), tp%vh(:, i)) + dvec(:, i)
            end do
            deallocate(dmat, dvec, ldamped)
         end if
      end associate

      return
   end subroutine swiftest_kick_accel_velocity_system

end submodule s_swiftest_kick
