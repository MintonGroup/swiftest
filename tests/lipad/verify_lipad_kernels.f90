! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

program verify_lipad_kernels
   !! author: David A. Minton
   !!
   !! Compares the Swiftest LIPAD physics kernels against the original routines of LIPAD (swift_lipadBC.f; Levison, 
   !! Duncan & Thommes 2012), which are compiled alongside from lipad_ref_*.f. Deterministic kernels are compared value by 
   !! value; the fragment mass sampler, which replaces LIPAD's rejection loop with a single deviate, is compared by a 
   !! two-sample Kolmogorov-Smirnov test. The random seed is fixed so that the statistical test is reproducible.
   !!
   !! Exits with a nonzero status if any comparison fails.
   use globals
   use lipad_kernels
   implicit none
   interface
      subroutine focusing_factor(m1,r1,m2,r2,a1,vcoll,msun,fg)
         real(8) :: m1,r1,m2,r2,a1,vcoll,msun,fg
      end subroutine
      subroutine size_fragparam(qdqstar,mlr,mlf,qpow)
         real(16) :: qdqstar,mlr,mlf,qpow
      end subroutine
      subroutine size_getmdist(p1,mlr,mlf,mfrag)
         real(16) :: p1,mlr,mlf,mfrag
      end subroutine
      real(8) function dragcoef(po,vrel,den,rsmall)
         real(8) :: po,vrel,den,rsmall
      end function
      subroutine set_script(u,l)
         real(8) :: u
         integer :: l
      end subroutine
      subroutine set_dust(zs,fl)
         real(8) :: zs,fl
      end subroutine
   end interface
   real(DP), parameter :: GMSUN = 4*PI**2      ! AU, yr, Msun units as in LIPAD
   real(DP), parameter :: DENS = 3.0_DP * 1.6832e6_DP * 4*PI**2  ! 3 g/cc in LIPAD's units (Msun/AU^3 * G)
   integer, parameter :: NTRIAL = 200000
   integer :: k, i, nbad
   real(DP) :: m1, m2, r1, r2, a, v, vh, vesc, fg_l, fg_s, rel, maxrel, x(8)
   real(16) :: q16, mlr16, mlf16, qp16, p16, mf16
   real(DP) :: qr, mlr, mlf, qpw, mf_s, maxabs
   real(DP) :: po, vrel, den, rs, ma, kn, cd_l, cd_s
   real(DP), allocatable :: samp_l(:), samp_s(:)
   real(DP), parameter :: qlist(3) = [0.5_DP, 1.2_DP, 2.0_DP]
   real(DP) :: ks, u, ulo, uu, ecc, sma, rr, cdf_mc, cdf_k, ea, mm
   integer :: nfail, seed_size
   integer, allocatable :: seed(:)

   nfail = 0
   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   seed(:) = 20120914
   call random_seed(put=seed)

   ! 1. Gravitational focusing factor
   maxrel = 0; nbad = 0
   do k = 1, NTRIAL
      call random_number(x)
      m1 = GMSUN * 10**(-15 + 8*x(1));  m2 = GMSUN * 10**(-15 + 8*x(2))
      r1 = (3*m1/(4*PI*DENS))**THIRD;   r2 = (3*m2/(4*PI*DENS))**THIRD
      a  = 0.5_DP * 10**(2*x(3))
      vh = sqrt(GMSUN/a) * ((m1+m2)/(3*GMSUN))**THIRD
      vesc = sqrt(2*(m1+m2)/(r1+r2))
      v = vh * 10**(-2 + 6*x(4))      ! from 0.01 v_Hill up to well above v_esc in most cases
      call focusing_factor(m1,r1,m2,r2,a,v,GMSUN,fg_l)
      fg_s = lipad_kernel_focusing_factor(m1,r1,m2,r2,a,v,GMSUN)
      rel = abs(fg_s-fg_l)/abs(fg_l)
      if (rel > maxrel) maxrel = rel
      if (rel > 1e-5_DP) nbad = nbad + 1
   end do
   write(*,'(a,es10.3,a,i0,a,i0)') '1. focusing_factor: max rel diff = ', maxrel, '; cases > 1e-5: ', nbad, ' / ', NTRIAL
   call check(nbad == 0)

   ! 2. Fragment parameters (LIPAD in real*16)
   maxabs = 0
   do k = 0, 4000
      qr = 10**(-3 + 6*real(k,DP)/4000)
      q16 = qr
      call size_fragparam(q16, mlr16, mlf16, qp16)
      call lipad_kernel_fragment_parameters(qr, mlr, mlf, qpw)
      maxabs = max(maxabs, abs(mlr-real(mlr16,DP)), abs(mlf-real(mlf16,DP)), abs(qpw-real(qp16,DP))/10)
   end do
   write(*,'(a,es10.3)') '2. size_fragparam: max abs diff (mlr, mlf, qpow/10) = ', maxabs
   call check(maxabs < 1e-7_DP)

   ! 3. Fragment mass sampler, deterministic: scripted accepted deviates vs remapped kernel deviates
   maxrel = 0; nbad = 0
   do k = 1, 200
      qr = 10**(-1 + 2.5_DP*real(k,DP)/200)      ! Q/Q* from 0.1 to ~30
      call lipad_kernel_fragment_parameters(qr, mlr, mlf, qpw)
      if ((mlr <= 0) .or. (mlf <= 0)) cycle
      ulo = u_lo_of(qpw, mlr, mlf)
      do i = 1, 50
         call random_number(u)
         uu = ulo + u*(1-ulo)
         call set_script(uu, 1)
         p16 = qpw/3.0_DP - 1.0_DP; mlr16 = mlr; mlf16 = mlf
         call size_getmdist(p16, mlr16, mlf16, mf16)
         mf_s = lipad_kernel_fragment_mass_icdf(u, qpw, mlr, mlf)
         if (real(mf16,DP) > 0) then
            rel = abs(mf_s - real(mf16,DP))/real(mf16,DP)
            maxrel = max(maxrel, rel)
            if (rel > 1e-8_DP) nbad = nbad + 1
         end if
      end do
   end do
   write(*,'(a,es10.3,a,i0)') '3. size_getmdist (deterministic): max rel diff = ', maxrel, '; cases > 1e-8: ', nbad
   call check(nbad == 0)

   ! 4. Fragment mass sampler, statistical: LIPAD rejection loop vs single-deviate kernel (two-sample KS statistic)
   allocate(samp_l(NTRIAL), samp_s(NTRIAL))
   do i = 1, 3
      qr = qlist(i)
      call lipad_kernel_fragment_parameters(qr, mlr, mlf, qpw)
      call set_script(0.0_DP, 0)
      do k = 1, NTRIAL
         p16 = qpw/3.0_DP - 1.0_DP; mlr16 = mlr; mlf16 = mlf
         call size_getmdist(p16, mlr16, mlf16, mf16)
         samp_l(k) = real(mf16,DP)
         call random_number(u)
         samp_s(k) = lipad_kernel_fragment_mass_icdf(u, qpw, mlr, mlf)
      end do
      ks = ks_stat(samp_l, samp_s)
      write(*,'(a,f5.1,a,f8.5,a,f8.5,a,f8.5,a)') '4. Q/Q* = ', qr, ': KS statistic = ', ks, &
            '  (critical values: 95% ', 1.358_DP*sqrt(2.0_DP/NTRIAL), ', 99.9% ', 1.949_DP*sqrt(2.0_DP/NTRIAL), ')'
      ! Pass/fail uses the 99.9% value: at 95% each of the three comparisons would fail by chance one time in twenty for an
      ! arbitrary seed. A real difference between the distributions does not shrink with NTRIAL, while chance fluctuations 
      ! fall as 1/sqrt(NTRIAL)
      call check(ks < 1.949_DP*sqrt(2.0_DP/NTRIAL))
   end do

   ! 5. Drag coefficient: LIPAD computes Ma and Kn internally; reproduce them and pass to the unit-free kernel
   call set_dust(0.05_DP, 1.25_DP)
   maxrel = 0
   do k = 1, NTRIAL
      call random_number(x)
      po = 0.3_DP * 10**(2*x(1)); vrel = 10**(-4 + 4*x(2)); den = 10**(-14 + 6*x(3)); rs = 10**(-14 + 7*x(4))
      cd_l = dragcoef(po, vrel, den, rs)
      ma = vrel*(po**(1.5_DP-1.25_DP))/(PI*1.67_DP*0.05_DP)
      kn = 8.85e-15_DP/(den*rs)
      cd_s = lipad_kernel_gas_drag_coefficient(ma, kn, LIPAD_GAMMA_GAS)
      maxrel = max(maxrel, abs(cd_s-cd_l)/cd_l)
   end do
   write(*,'(a,es10.3)') '5. dragcoef: max rel diff = ', maxrel
   call check(maxrel < 1e-4_DP)

   ! 6. Orbit-averaged radial CDF vs Monte Carlo over mean anomaly
   maxabs = 0
   do i = 1, 20
      call random_number(x)
      sma = 1 + x(1); ecc = 0.95_DP*x(2); rr = sma*(1 - ecc + 2*ecc*x(3))
      cdf_k = lipad_kernel_orbit_radial_cdf(sma, ecc, rr)
      cdf_mc = 0
      do k = 1, NTRIAL
         mm = TWOPI*(real(k,DP)-0.5_DP)/NTRIAL
         ea = mm
         do nbad = 1, 50
            ea = ea - (ea - ecc*sin(ea) - mm)/(1 - ecc*cos(ea))
         end do
         if (sma*(1-ecc*cos(ea)) < rr) cdf_mc = cdf_mc + 1
      end do
      maxabs = max(maxabs, abs(cdf_k - cdf_mc/NTRIAL))
   end do
   write(*,'(a,es10.3)') '6. orbit radial CDF vs quadrature over mean anomaly: max abs diff = ', maxabs
   call check(maxabs < 1e-4_DP)

   if (nfail > 0) then
      write(*,'(i0,a)') nfail, ' comparison(s) FAILED'
      error stop 1
   end if
   write(*,'(a)') 'All LIPAD kernel comparisons passed'

contains

   subroutine check(lpass)
      !! Prints the result of the comparison just reported and counts a failure
      logical, intent(in) :: lpass
      if (lpass) then
         write(*,'(a)') '   PASS'
      else
         write(*,'(a)') '   FAIL'
         nfail = nfail + 1
      end if
   end subroutine check

   pure function u_lo_of(qpow, mlr, mlf) result(ulo)
      !! Replicates the kernel's accepted-interval lower bound
      real(DP), intent(in) :: qpow, mlr, mlf
      real(DP) :: ulo, p1, p11, p12, mftot, capk1
      mftot = 1 - mlr; p1 = qpow/3 - 1; p11 = p1 + 1; p12 = p1 + 2
      capk1 = -p11/mlf**p11
      ulo = -capk1*mlf**p12/(p12*mftot)
   end function u_lo_of

   function ks_stat(a, b) result(d)
      real(DP), intent(inout) :: a(:), b(:)
      real(DP) :: d
      integer :: ia, ib, n
      n = size(a)
      call sort(a); call sort(b)
      ia = 1; ib = 1; d = 0
      do while (ia <= n .and. ib <= n)
         if (a(ia) <= b(ib)) then
            ia = ia + 1
         else
            ib = ib + 1
         end if
         d = max(d, abs(real(ia-ib,DP))/n)
      end do
   end function ks_stat

   recursive subroutine sort(v)
      real(DP), intent(inout) :: v(:)
      real(DP) :: p, t
      integer :: i, j
      if (size(v) < 2) return
      p = v(size(v)/2); i = 1; j = size(v)
      do
         do while (v(i) < p); i = i + 1; end do
         do while (v(j) > p); j = j - 1; end do
         if (i >= j) exit
         t = v(i); v(i) = v(j); v(j) = t
         i = i + 1; j = j - 1
      end do
      call sort(v(:j)); call sort(v(j+1:))
   end subroutine sort

end program verify_lipad_kernels
