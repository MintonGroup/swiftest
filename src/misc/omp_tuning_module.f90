! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module omp_tuning
   !! author: David A. Minton
   !!
   !! Chooses the number of OpenMP threads for each parallel region from the work in that region.
   !!
   !! A region with work W (in "pair units": the cost of one point-mass gravity pair) run on n threads takes about
   !!
   !!     T(n) = W * c / n + F(n)
   !!
   !! where c is the serial time per pair unit and F(n) the effective cost of using a team of n threads (F(1) = 0).
   !! omp_tuning_calibrate measures both once, on the machine at hand, because they differ a lot between platforms:
   !! with libgomp on macOS every barrier goes through the kernel (no futexes) and threads land on cores of different
   !! speeds, while a Linux node is much cheaper. F(n) is measured as T(n) - T(1)/n on a region shaped like the real
   !! kernels and preceded by an idle gap, as between the regions of a real step, so it includes what an empty-region
   !! benchmark misses: waking sleeping threads, waiting for the slowest core, moving data between caches.
   !!
   !! omp_tuning_nthreads returns 1 or the caller's OMP_NUM_THREADS N, whichever makes T(n) smaller, so a small region (an
   !! RMVS substep check on a handful of test particles, say) runs serially while a large one uses every thread, whatever
   !! the rest of the system looks like. It never returns a team size in between: libgomp keeps one pool of threads, and
   !! regions asking for teams of different sizes make it destroy and create threads at every change.
   !!
   !! Usage in a parallel region::
   !!
   !!     nt = omp_tuning_nthreads(work)
   !!     !$omp parallel do num_threads(nt) if(nt > 1) ...
   !!
   !! The environment variable SWIFTEST_OMP_FORK_COST_SCALE multiplies the measured F(n) (a tuning knob: larger values
   !! mean fewer threads; 1 by default). SWIFTEST_OMP_FORK_COST and SWIFTEST_OMP_PAIR_COST (seconds) replace the
   !! measured F(n), for every n >= 2, and c: the team sizes then follow from the work alone, whatever the load on the
   !! machine, which is what the tests need.
   use globals
   !$ use omp_lib
   implicit none
   private
   public :: omp_tuning_calibrate, omp_tuning_nthreads, omp_tuning_max_threads, omp_tuning_fork_cost, &
             omp_tuning_pair_cost, omp_tuning_report

   integer(I4B), save :: max_threads = 1
      !! Largest team size allowed (the caller's omp_get_max_threads() at calibration)
   real(DP), dimension(:), allocatable, save :: fork_cost
      !! Effective cost F(n) (s) of a team of n threads, fork_cost(1) = 0, non-decreasing in n
   real(DP), save :: pair_cost = 1.0e-9_DP
      !! Serial time (s) of one pair unit of work
   real(DP), save :: min_work = huge(1.0_DP)
      !! Work (pair units) below which no team size beats a serial run: the fast path in omp_tuning_nthreads
   logical, save :: lcalibrated = .false.
   logical, save :: ldebug = .false.
      !! SWIFTEST_OMP_DEBUG set: count the regions by work (log2 bins) and chosen team size, for omp_tuning_report
   integer(I8B), dimension(0:63, 0:1024), save :: hist = 0_I8B

   ! Calibration workload: CAL_NTP x CAL_NPL pairs (tens of us serially) in tiles like the real kernel, each run preceded
   ! by ~CAL_GAP s of unrelated serial work
   integer(I4B), parameter :: CAL_NTP = 8192, CAL_NPL = 16, CAL_TILE = 256
   real(DP),     parameter :: CAL_GAP = 4.0e-5_DP
   real(DP),     parameter :: FORK_COST_MIN = 1.0e-6_DP
      !! Least effective cost (s) of a team of two or more threads: no runtime forks and joins a team faster, so a
      !! smaller measured value is noise (a slow serial timing on a busy machine), not a cheap team
   real(DP), dimension(:), allocatable, save :: ctx, cty, ctz, cax, cay, caz
   real(DP), dimension(CAL_NPL), save :: cpx, cpy, cpz, cgm
   integer(I4B), save :: gap_iters = 0
   real(DP), save :: gap_time = 0.0_DP
   real(DP), dimension(4), save :: sink = 0.0_DP
      !! Written by the calibration loops so the compiler cannot remove them

contains

   subroutine omp_tuning_calibrate(lforce)
      !! author: David A. Minton
      !!
      !! Measures c and F(n) for the team sizes up to omp_get_max_threads(). Takes a few tens of milliseconds; done once,
      !! or again when lforce is .true. (e.g. at the start of each run, in case OMP_NUM_THREADS changed).
      implicit none
      ! Arguments
      logical, intent(in), optional :: lforce
         !! Recalibrate even if already calibrated
      ! Internals
      integer(I4B) :: n, nprev, k, m, ierr, nchar
      integer(I4B), dimension(:), allocatable :: sizes
      real(DP) :: t, tser, scale
      character(len=64) :: env
      logical :: lredo

      lredo = .false.
      if (present(lforce)) lredo = lforce
      if (lcalibrated .and. .not. lredo) return
      !$ if (omp_in_parallel()) return

      max_threads = 1
      !$ max_threads = omp_get_max_threads()
      if (allocated(fork_cost)) deallocate(fork_cost)
      allocate(fork_cost(max_threads))
      fork_cost(:) = 0.0_DP
      min_work = huge(1.0_DP)

      call setup_workload()
      call kernel_time(1, tser, lfastest=.true.)
      pair_cost = tser / (real(CAL_NTP, DP) * CAL_NPL)

      if (max_threads > 1) then
         ! F(n) for a ladder of team sizes plus the maximum, interpolated in between
         sizes = ladder(max_threads)
         call kernel_time(max_threads, t) ! warm-up: creates the thread pool
         nprev = 1
         do k = 1, size(sizes)
            n = sizes(k)
            call kernel_time(n, t)
            fork_cost(n) = max(t - tser / n, fork_cost(nprev), FORK_COST_MIN)
            do m = nprev + 1, n - 1
               fork_cost(m) = fork_cost(nprev) + (fork_cost(n) - fork_cost(nprev)) * real(m - nprev, DP) &
                                                                                   / real(n - nprev, DP)
            end do
            nprev = n
         end do

         if (env_real("SWIFTEST_OMP_FORK_COST", t)) fork_cost(2:) = t
         if (env_real("SWIFTEST_OMP_PAIR_COST", t)) pair_cost = t

         scale = 1.0_DP
         call get_environment_variable("SWIFTEST_OMP_FORK_COST_SCALE", env, nchar, ierr)
         if (ierr == 0 .and. nchar > 0) then
            read(env, *, iostat=ierr) t
            if (ierr == 0 .and. t > 0.0_DP) scale = t
         end if
         fork_cost(:) = fork_cost(:) * scale

         ! Below this the full team does not pay for itself: W c - W c / N < F(N)
         min_work = fork_cost(max_threads) / (pair_cost * (1.0_DP - 1.0_DP / max_threads))
      end if

      deallocate(ctx, cty, ctz, cax, cay, caz)
      call get_environment_variable("SWIFTEST_OMP_DEBUG", env, nchar, ierr)
      ldebug = (ierr == 0 .and. nchar > 0)
      hist(:,:) = 0_I8B
      lcalibrated = .true.

      return
   end subroutine omp_tuning_calibrate


   function omp_tuning_nthreads(work) result(nt)
      !! author: David A. Minton
      !!
      !! Team size for a region with work W pair units: the full team N if W * c / N + F(N) < W * c, and otherwise 1 (run
      !! serially). Also 1 when OpenMP is off or inside an active parallel region.
      implicit none
      ! Arguments
      integer(I8B), intent(in) :: work
         !! Work in the region, in pair units
      ! Result
      integer(I4B) :: nt
         !! Number of threads to use
      ! Internals
      real(DP) :: tw

      nt = 1
      !$ if (.not. lcalibrated) call omp_tuning_calibrate()
      if (max_threads <= 1) return
      if (real(work, DP) < min_work) return
      !$ if (omp_in_parallel()) return

      ! Serial or the full team, nothing in between: libgomp keeps one pool of threads, and a run whose regions ask for
      ! teams of different sizes has it destroy and create threads over and over (in a SyMBA run with ~5000 bodies on 8
      ! threads, most of the main thread's time). So the choice is only whether the full team beats a serial run.
      tw = real(work, DP) * pair_cost
      if (tw / max_threads + fork_cost(max_threads) < tw) nt = max_threads
      if (ldebug) call tally(work, nt)

      return
   end function omp_tuning_nthreads


   subroutine tally(work, nt)
      !! author: David A. Minton
      !!
      !! Debug histogram of region work and team size
      implicit none
      integer(I8B), intent(in) :: work
         !! Work in the region, in pair units
      integer(I4B), intent(in) :: nt
         !! Team size used for the region
      integer(I4B) :: b
      b = 0
      if (work > 0_I8B) b = min(63, int(log(real(work, DP)) / log(2.0_DP)))
      hist(b, min(nt, 1024)) = hist(b, min(nt, 1024)) + 1_I8B
   end subroutine tally


   subroutine omp_tuning_report(unit)
      !! author: David A. Minton
      !!
      !! With SWIFTEST_OMP_DEBUG set, write how many threaded regions ran, by work and team size (serial regions above
      !! the fast-path cutoff are counted as team size 1)
      implicit none
      integer(I4B), intent(in) :: unit
         !! Fortran unit to write the report to
      integer(I4B) :: b, n
      if (.not. ldebug) return
      write(unit, '(a)') ' OpenMP regions by work (pair units, log2 bin) and team size:'
      do b = 0, 63
         do n = 1, 1024
            if (hist(b, n) > 0_I8B) write(unit, '(a,i3,a,es9.2,a,i4,a,i12)') '   bin ', b, ' (~', 2.0_DP**b, &
                                                                         ')  threads ', n, '  regions ', hist(b, n)
         end do
      end do
   end subroutine omp_tuning_report


   function env_real(name, val) result(lset)
      !! author: David A. Minton
      !!
      !! Read a positive real from environment variable name; .false. (val unchanged) if it is unset or not one
      implicit none
      character(len=*), intent(in)    :: name
         !! Name of the environment variable
      real(DP),         intent(inout) :: val
         !! Value read from the variable (unchanged if not set)
      logical :: lset
         !! True if the variable held a positive real
      character(len=64) :: env
      integer(I4B) :: nchar, ierr
      real(DP) :: x
      lset = .false.
      call get_environment_variable(name, env, nchar, ierr)
      if (ierr /= 0 .or. nchar == 0) return
      read(env, *, iostat=ierr) x
      if (ierr /= 0 .or. .not. (x > 0.0_DP)) return
      val = x
      lset = .true.
   end function env_real


   function omp_tuning_max_threads() result(n)
      !! author: David A. Minton
      !!
      !! Largest team size omp_tuning_nthreads can return
      implicit none
      integer(I4B) :: n
         !! Largest team size
      !$ if (.not. lcalibrated) call omp_tuning_calibrate()
      n = max_threads
   end function omp_tuning_max_threads


   function omp_tuning_fork_cost(n) result(t)
      !! author: David A. Minton
      !!
      !! Effective cost F(n) (s) of a team of n threads
      implicit none
      integer(I4B), intent(in) :: n
         !! Team size
      real(DP) :: t
         !! Effective cost F(n) (s)
      t = 0.0_DP
      if (.not. allocated(fork_cost)) return
      t = fork_cost(max(1, min(n, size(fork_cost))))
   end function omp_tuning_fork_cost


   function omp_tuning_pair_cost() result(t)
      !! author: David A. Minton
      !!
      !! Serial time (s) of one pair unit of work
      implicit none
      real(DP) :: t
         !! Serial time per pair unit (s)
      t = pair_cost
   end function omp_tuning_pair_cost


   function ladder(nmax) result(sizes)
      !! author: David A. Minton
      !!
      !! Team sizes to measure: 2, 3, 4, 6, 8, 12, 16, 24, ... below nmax, then nmax itself
      implicit none
      integer(I4B), intent(in) :: nmax
         !! Largest team size
      integer(I4B), dimension(:), allocatable :: sizes
         !! Team sizes to measure
      integer(I4B), dimension(64) :: buf
      integer(I4B) :: n, k

      k = 0
      n = 2
      do while (n < nmax)
         k = k + 1
         buf(k) = n
         if (n + n / 2 < nmax) then
            k = k + 1
            buf(k) = n + n / 2
         end if
         n = 2 * n
      end do
      k = k + 1
      buf(k) = nmax
      sizes = buf(1:k)
   end function ladder


   subroutine setup_workload()
      !! author: David A. Minton
      !!
      !! Positions for the calibration kernel, and the gap loop length that takes about CAL_GAP seconds
      implicit none
      integer(I4B) :: i, j
      real(DP) :: t0, t1

      if (.not. allocated(ctx)) allocate(ctx(CAL_NTP), cty(CAL_NTP), ctz(CAL_NTP), cax(CAL_NTP), cay(CAL_NTP), &
                                         caz(CAL_NTP))
      do i = 1, CAL_NTP
         ctx(i) = 1.0_DP + 0.001_DP * i
         cty(i) = 0.5_DP - 0.0007_DP * i
         ctz(i) = 0.01_DP * sin(real(i, DP))
      end do
      do j = 1, CAL_NPL
         cpx(j) = 3.0_DP * cos(real(j, DP))
         cpy(j) = 3.0_DP * sin(real(j, DP))
         cpz(j) = 0.0_DP
         cgm(j) = 1.0e-6_DP
      end do

      gap_iters = 1000
      do
         call wtime(t0)
         call gap()
         call wtime(t1)
         if (t1 - t0 >= CAL_GAP .or. gap_iters > 100000000) exit
         gap_iters = gap_iters * 2
      end do
      call wtime(t0)
      do i = 1, 8
         call gap()
      end do
      call wtime(t1)
      gap_time = (t1 - t0) / 8
   end subroutine setup_workload


   subroutine kernel_time(n, t, lfastest)
      !! author: David A. Minton
      !!
      !! Time (s) of one representative region on n threads (n = 1: serial), not counting the idle gap before it. The
      !! median over batches, so the occasional slow wake-up counts but a rare outlier does not; or, with lfastest, the
      !! fastest batch, for the serial time, which interruptions can only make slower.
      implicit none
      integer(I4B), intent(in)           :: n
         !! Number of threads
      real(DP),     intent(out)          :: t
         !! Time of one region (s)
      logical,      intent(in), optional :: lfastest
         !! Return the fastest batch instead of the median
      integer(I4B), parameter :: NREP = 8, NBATCH = 7
      real(DP), dimension(NBATCH) :: tb
      real(DP) :: t0, t1
      integer(I4B) :: ib, rep

      do ib = 1, NBATCH
         call wtime(t0)
         do rep = 1, NREP
            call gap()
            call pair_kernel(n)
         end do
         call wtime(t1)
         tb(ib) = (t1 - t0) / NREP
      end do
      call sort_small(tb)
      t = tb((NBATCH + 1) / 2)
      if (present(lfastest)) then
         if (lfastest) t = tb(1)
      end if
      t = max(t - gap_time, 1.0e-9_DP)
   end subroutine kernel_time


   subroutine gap()
      !! author: David A. Minton
      !!
      !! About CAL_GAP seconds of serial work that does not touch the kernel's data
      implicit none
      integer(I4B) :: i
      real(DP) :: acc
      acc = sink(2)
      do i = 1, gap_iters
         acc = acc + sqrt(abs(acc) + real(i, DP))
      end do
      sink(2) = acc * 1.0e-300_DP
   end subroutine gap


   subroutine pair_kernel(n)
      !! author: David A. Minton
      !!
      !! The test particle gravity kernel shape: tiles of particles against CAL_NPL planets, parallel over the tiles
      implicit none
      integer(I4B), intent(in) :: n
         !! Number of threads
      integer(I4B) :: ib, i, j
      real(DP) :: rx, ry, rz, r2, fac

      !$omp parallel do num_threads(n) if(n > 1) schedule(static) default(private) &
      !$omp shared(ctx, cty, ctz, cax, cay, caz, cpx, cpy, cpz, cgm)
      do ib = 1, CAL_NTP, CAL_TILE
         do i = ib, ib + CAL_TILE - 1
            cax(i) = 0.0_DP
            cay(i) = 0.0_DP
            caz(i) = 0.0_DP
         end do
         do j = 1, CAL_NPL
            !$omp simd private(rx, ry, rz, r2, fac)
            do i = ib, ib + CAL_TILE - 1
               rx = ctx(i) - cpx(j)
               ry = cty(i) - cpy(j)
               rz = ctz(i) - cpz(j)
               r2 = rx * rx + ry * ry + rz * rz
               fac = cgm(j) / (r2 * sqrt(r2))
               cax(i) = cax(i) - fac * rx
               cay(i) = cay(i) - fac * ry
               caz(i) = caz(i) - fac * rz
            end do
         end do
      end do
      !$omp end parallel do
      sink(3) = sink(3) + 1.0e-300_DP * (cax(1) + cay(CAL_NTP) + caz(CAL_NTP / 2))
   end subroutine pair_kernel


   subroutine sort_small(a)
      !! author: David A. Minton
      !!
      !! Insertion sort of a short array
      implicit none
      real(DP), dimension(:), intent(inout) :: a
         !! Array to sort in place in ascending order
      integer(I4B) :: i, j
      real(DP) :: x
      do i = 2, size(a)
         x = a(i)
         j = i - 1
         do while (j >= 1)
            if (a(j) <= x) exit
            a(j + 1) = a(j)
            j = j - 1
         end do
         a(j + 1) = x
      end do
   end subroutine sort_small


   subroutine wtime(t)
      !! author: David A. Minton
      !!
      !! Wall clock (s): omp_get_wtime with OpenMP, system_clock without
      implicit none
      real(DP), intent(out) :: t
         !! Wall clock time (s)
      integer(I8B) :: count, rate
      call system_clock(count, rate)
      t = real(count, DP) / real(rate, DP)
      !$ t = omp_get_wtime()
   end subroutine wtime

end module omp_tuning
