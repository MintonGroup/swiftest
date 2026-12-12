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
      subroutine set_gas(dg0,gp,zs,fl,ri,rf,td,tl0,dtl,dc)
         real(8) :: dg0,gp,zs,fl,ri,rf,td,tl0,dtl,dc
      end subroutine
      subroutine a_drag1(iloop,time,msun,id,rpl,rsmall,x,y,z,vx,vy,vz,agasx,agasy,agasz)
         integer :: iloop,id
         real(8) :: time,msun,rpl,rsmall,x,y,z,vx,vy,vz,agasx,agasy,agasz
      end subroutine
      subroutine set_seq(u,n)
         integer :: n
         real(8) :: u(n)
      end subroutine
      subroutine set_migr(apl,pmassi,pradi,arnldki)
         real(8) :: apl,pmassi,pradi,arnldki
      end subroutine
      subroutine migr_ovrlap(ipl,a,e,lovrlap)
         integer :: ipl
         real(8) :: a,e
         logical :: lovrlap
      end subroutine
      subroutine migr_get_den(a,e,inc,pou,zu,den)
         real(8) :: a,e,inc,pou,zu,den
      end subroutine
      subroutine migr_get_4v_solns(a,e,inc,xc,yc,zc,vx,vy,vz,iret,lbad)
         real(8) :: a,e,inc,xc,yc,zc,vx(4),vy(4),vz(4)
         integer :: iret
         logical :: lbad
      end subroutine
      subroutine migr_lifetime(a,e,inc,Nenctr,ruse,Prob,xret,yret,zret,vxret,vyret,vzret)
         real(8) :: a,e,inc,ruse,Prob,xret,yret,zret,vxret,vyret,vzret
         integer :: Nenctr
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
   real(DP) :: rh(3), vel(3), vg(3), acc_l(3), acc_s(3), dg0, gp, zs0, fl, tdec, tt, dc, zs, rho, cs, eta, fac, vk
   integer, allocatable :: seed(:)
   integer(I8B) :: pbits(4)
   logical :: lkat
   real(DP) :: umean, uvar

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

   ! 7. Gas drag acceleration: LIPAD's a_drag1 against the gas kernels assembled the way lipad_gas_drag_system does. 
   ! LIPAD's units: AU, years, and densities times G (deng0 in Msun/AU^3 times 4 pi^2). The sound speed of dragcoef 
   ! rounds sqrt(2 gamma) to 1.67, which is 0.2% from the value for gamma = 1.4. Since the drag coefficient jumps by up to
   ! 80% at Mach 1, the kernels are given LIPAD's sound speed, and the operator's sound speed is checked against it 
   ! separately
   maxrel = 0
   maxabs = 0
   do k = 1, NTRIAL
      call random_number(x)
      dg0 = 1.4e-9_DP * 10**(-2 + 4*x(1)) * 1.6832e6_DP * GMSUN
      gp = 2.0_DP + x(2); zs0 = 0.03_DP + 0.04_DP*x(3); fl = 1.0_DP + 0.3_DP*x(4)
      tdec = 1e6_DP; tt = 1e6_DP*x(5); dc = 1.0_DP + 2*x(6)
      call set_gas(dg0, gp, zs0, fl, 0.0_DP, 1e3_DP, tdec, -1.0_DP, 1.0_DP, dc)
      po = 0.3_DP * 10**(2*x(7))
      call random_number(x)
      zs = lipad_kernel_gas_scale_height(zs0, po, 1.0_DP, fl)
      rh = [po*cos(TWOPI*x(1)), po*sin(TWOPI*x(1)), zs*(4*x(2) - 2)]
      vk = sqrt(GMSUN/norm2(rh))
      vel = vk * [-rh(2)/po, rh(1)/po, 0.0_DP] + vk * 10**(-4 + 3.5_DP*x(3)) * [x(4)-0.5_DP, x(5)-0.5_DP, x(6)-0.5_DP]
      rs = 10**(-12 + 8*x(7))         ! 15 cm to 15000 km
      call a_drag1(1, tt, GMSUN, 2, rs, rs, rh(1), rh(2), rh(3), vel(1), vel(2), vel(3), acc_l(1), acc_l(2), acc_l(3))
      fac = exp(-tt/tdec)
      rho = fac * lipad_kernel_gas_density(dg0, po, rh(3), 1.0_DP, gp, zs)
      cs = sqrt(0.5_DP * LIPAD_GAMMA_GAS * GMSUN / po) * zs / po        ! as in lipad_gas_drag_system
      maxabs = max(maxabs, abs(cs / (PI * 1.67_DP * zs0 * po**(fl - 1.5_DP)) - 1))
      cs = PI * 1.67_DP * zs0 * po**(fl - 1.5_DP)
      eta = lipad_kernel_gas_eta(zs / (sqrt(2.0_DP) * po), 2*fl - 3.0_DP - gp)
      vg = lipad_kernel_gas_velocity(rh, GMSUN, eta)
      acc_s = -lipad_kernel_gas_drag_rate(norm2(vel - vg), rho, cs, 8.85e-15_DP/rho, rs, dc*1.6832e6_DP*GMSUN, &
                                          LIPAD_GAMMA_GAS) * (vel - vg)
      if (norm2(acc_l) > 0) maxrel = max(maxrel, norm2(acc_s - acc_l)/norm2(acc_l))
   end do
   write(*,'(a,es10.3,a,es10.3)') '7. a_drag1: max rel diff = ', maxrel, '; sound speed rel diff = ', maxabs
   call check((maxrel < 3e-4_DP) .and. (maxabs < 3e-3_DP))

   ! 8. Philox4x32-10 against the known-answer vectors of the Random123 library (kat_vectors), and the mean and variance of
   ! uniform deviates drawn from consecutive counters
   pbits = lipad_kernel_philox4x32([0_I8B, 0_I8B, 0_I8B, 0_I8B], [0_I8B, 0_I8B])
   lkat = all(pbits == [1713891541_I8B, 3781805453_I8B, 3159862348_I8B, 2600524760_I8B])
   pbits = lipad_kernel_philox4x32([4294967295_I8B, 4294967295_I8B, 4294967295_I8B, 4294967295_I8B], &
                                   [4294967295_I8B, 4294967295_I8B])
   lkat = lkat .and. all(pbits == [1083123565_I8B, 1103641358_I8B, 2718681030_I8B, 1834242557_I8B])
   pbits = lipad_kernel_philox4x32([608135816_I8B, 2242054355_I8B, 320440878_I8B, 57701188_I8B], &
                                   [2752067618_I8B, 698298832_I8B])
   lkat = lkat .and. all(pbits == [3513581065_I8B, 2499661035_I8B, 1342301216_I8B, 605187745_I8B])
   umean = 0; uvar = 0
   do k = 1, NTRIAL
      pbits = lipad_kernel_philox4x32([int(k, I8B), 7_I8B, 0_I8B, 0_I8B], [12345_I8B, 678_I8B])
      u = lipad_kernel_uniform53(pbits(1), pbits(2))
      umean = umean + u
      uvar = uvar + (u - 0.5_DP)**2
   end do
   umean = umean / NTRIAL
   uvar = uvar / NTRIAL
   write(*,'(a,l1,a,es10.3,a,es10.3)') '8. Philox4x32-10: known answers ', lkat, '; mean - 1/2 = ', umean - 0.5_DP, &
                                       '; variance - 1/12 = ', uvar - 1.0_DP / 12
   call check(lkat .and. (abs(umean - 0.5_DP) < 5 / sqrt(12.0_DP * NTRIAL)) .and. (abs(uvar - 1.0_DP / 12) < 5e-3_DP / 12))

   ! 9. Encounters of a sub-embryo with single planetesimals (migration): orbit overlap, spatial density, the four
   !    velocities through a point, and the entry rate and state, against LIPAD's migr_* routines fed the same deviates.
   !    LIPAD prints warnings when a point falls just off the part of the sphere an orbit can reach; they are expected
   block
      integer, parameter :: NMIG = 20000
      real(DP), parameter :: APL = 1.0_DP, MPL = 2.0e-9_DP, AK = 7.0_DP
      real(DP) :: am, em, im, ruse, den_l, den_s, prob_l, prob_s, xl(3), vl(3), xs(3), vs(3), maxden, maxprob, maxxv
      real(DP) :: vx_l(4), vy_l(4), vz_l(4), vx_s(4), vy_s(4), vz_s(4), max4v, useq(LIPAD_MIGR_NDEV), pt(3), probmax, dprobmax
      logical :: lov_l, lov_s, lbad_l, lbad_s
      integer :: nov, n4v, nprob, iret

      call set_migr(APL, MPL, 1.0e-5_DP, AK)
      ruse = AK * AK * APL * (MPL / 3)**(1.0_DP / 3)
      nov = 0; n4v = 0; nprob = 0
      maxden = 0; max4v = 0; maxprob = 0; maxxv = 0; probmax = 0; dprobmax = 0
      do k = 1, NMIG
         call random_number(x(1:6))
         am = APL + (2 * x(1) - 1) * 0.06_DP
         em = 1.0e-4_DP + 0.02_DP * x(2)
         im = 1.0e-4_DP + 0.01_DP * x(3)
         call migr_ovrlap(1, am, em, lov_l)
         lov_s = lipad_kernel_migr_overlap(APL, MPL, AK, am, em)
         if (lov_l .neqv. lov_s) nov = nov + 1

         ! A point within the radial and vertical reach of the orbit
         rr = am * (1 + em * (2 * x(4) - 1))
         pt(3) = rr * sin(im) * (2 * x(5) - 1)
         pt(1) = sqrt(rr**2 - pt(3)**2) * cos(2 * PI * x(6))
         pt(2) = sqrt(rr**2 - pt(3)**2) * sin(2 * PI * x(6))
         call migr_get_den(am, em, im, hypot(pt(1), pt(2)), pt(3), den_l)
         den_s = lipad_kernel_migr_density(am, em, im, hypot(pt(1), pt(2)), pt(3))
         if (den_l > 0) maxden = max(maxden, abs(den_s / den_l - 1))
         if ((den_l > 0) .neqv. (den_s > 0)) maxden = huge(1.0_DP)
         if (den_l > 0) then
            iret = 0
            call migr_get_4v_solns(am, em, im, pt(1), pt(2), pt(3), vx_l, vy_l, vz_l, iret, lbad_l)
            call lipad_kernel_migr_velocities(am, em, im, pt(1), pt(2), pt(3), vx_s, vy_s, vz_s, lbad_s)
            if (lbad_l .neqv. lbad_s) n4v = n4v + 1
            if (.not. lbad_l) max4v = max(max4v, maxval(abs([vx_s - vx_l, vy_s - vy_l, vz_s - vz_l])) / sqrt(1 / am))
         end if

         ! The entry rate and state, from the same deviates
         if (mod(k, 4) == 0) then
            call random_number(useq)
            call set_seq(useq, LIPAD_MIGR_NDEV)
            call migr_lifetime(am, em, im, 1, ruse, prob_l, xl(1), xl(2), xl(3), vl(1), vl(2), vl(3))
            call lipad_kernel_migr_entry(am, em, im, APL, ruse, useq, prob_s, xs, vs)
            if ((prob_l > 0) .neqv. (prob_s > 0)) nprob = nprob + 1
            if (prob_l > 0) then
               maxprob = max(maxprob, abs(prob_s / prob_l - 1))
               probmax = max(probmax, prob_l)
               dprobmax = max(dprobmax, abs(prob_s - prob_l))
               maxxv = max(maxxv, maxval(abs(xs - xl)) / APL, maxval(abs(vs - vl)) / sqrt(1 / APL))
            end if
         end if
      end do
      call set_script(0.0_DP, 0)
      write(*,'(a,i0,a,es10.3,a,i0,a,es10.3)') '9. migration: overlap mismatches ', nov, '; density max rel diff ', &
         maxden, '; 4v mismatches ', n4v, ', max diff ', max4v
      write(*,'(a,i0,a,es10.3,a,es10.3,a,es10.3)') '   entry: rate zero/nonzero mismatches ', nprob, &
         '; rate max rel diff ', maxprob, ' (max diff / largest rate ', dprobmax / probmax, '); entry state max diff ', maxxv
      ! Near the orbit's turning points the density is the inverse square root of a difference of nearly equal numbers,
      ! so rounding differences between the two builds (contracted multiply-adds) are amplified there. For the same
      ! reason the entry rate of an orbit that only grazes the encounter sphere is a small difference of large terms, so
      ! its relative error can reach a few 1e-5 (2.3e-5 at a rate 100 times below the largest) while its absolute error
      ! stays below 2e-7 of the largest rate in the sample: the rate is compared on that absolute scale. The entry state comes out of a
      ! Bulirsch-Stoer integration of the encounter (per-step tolerance 1e-12) whose close approach amplifies rounding
      ! differences to a few 1e-9, hence the tolerance of 1e-7 (in units of the orbit's size and circular speed)
      call check((nov == 0) .and. (maxden < 1e-5_DP) .and. (n4v == 0) .and. (max4v < 1e-12_DP) .and. (nprob == 0) &
                 .and. (dprobmax < 1e-6_DP * probmax) .and. (maxxv < 1e-7_DP))
   end block

   ! 10. Gaps in the gas disk: which bodies open gaps, the gap edges and the repulsive extent (LIPAD's gaps_gen), and the
   ! factor on eta beyond a gap (gaps_replu), for random gas disks and random sets of embryos. LIPAD writes the sound speed
   ! as 1.183 H Omega, the kernel as sqrt(gamma) H Omega, 2e-4 apart, so bodies within 1e-3 of the gap criterion's
   ! threshold may be classified differently and are not counted.
   block
      interface
         subroutine set_gaps(alpha, lrep)
            real(8) :: alpha
            logical :: lrep
         end subroutine
         subroutine get_gaps(n, ain, aout, arep)
            integer :: n
            real(8) :: ain(*), aout(*), arep(*)
         end subroutine
         subroutine ref_gaps_gen(t, nbod, nbodm, mass, xh, yh)
            integer :: nbod, nbodm
            real(8) :: t, mass(*), xh(*), yh(*)
         end subroutine
         real(8) function ref_gaps_replu(id, po)
            integer :: id
            real(8) :: po
         end function
      end interface
      integer, parameter :: NB = 8
      real(DP) :: mass(NB + 1), xh(NB + 1), yh(NB + 1), ain(NB), aout(NB), arep(NB), alpha, rb, phi
      real(DP) :: kin(NB), kout(NB), krep(NB), dgap, drep, test, hgt, q, f_l, f_k, maxgap, maxeta
      integer :: ngl, ngk, j, nskip, nmis
      logical :: lopen, lnear

      maxgap = 0; maxeta = 0; nskip = 0; nmis = 0
      do k = 1, 20000
         call random_number(x)
         dg0 = 1.4e-9_DP * 10**(-1 + 2*x(1)) * 1.6832e6_DP * GMSUN
         gp = 2.0_DP + x(2); zs0 = 0.03_DP + 0.04_DP*x(3); fl = 1.0_DP + 0.3_DP*x(4)
         call set_gas(dg0, gp, zs0, fl, 0.3_DP, 50.0_DP, 1e6_DP, -1.0_DP, 1.0_DP, 3.0_DP)
         alpha = 10**(-4 + 2*x(5))
         call set_gaps(alpha, .true.)
         mass(1) = GMSUN
         lnear = .false.
         ngk = 0
         do j = 1, NB
            call random_number(x)
            mass(j + 1) = GMSUN * 10**(-6 + 4*x(1))
            rb = 0.2_DP * 10**(2.5_DP*x(2))      ! some outside the gas disk (0.3 to 50 AU)
            phi = TWOPI * x(3)
            xh(j + 1) = rb * cos(phi); yh(j + 1) = rb * sin(phi)
            zs = lipad_kernel_gas_scale_height(zs0, rb, 1.0_DP, fl)
            if ((rb < 0.3_DP) .or. (rb > 50.0_DP)) cycle
            call lipad_kernel_gas_gap(GMSUN, mass(j + 1), rb, zs, LIPAD_GAMMA_GAS, alpha, lopen, dgap, drep)
            ! The criterion, to find bodies at its threshold
            hgt = zs / sqrt(2.0_DP); q = mass(j + 1) / GMSUN
            test = 0.75_DP * hgt / (rb * (q/3)**(1.0_DP/3)) + 50 / (q * (1/(LIPAD_GAMMA_GAS * (hgt/rb)**2)) / alpha)
            if (abs(test - 1) < 1e-3_DP) lnear = .true.
            if (lopen) then
               ngk = ngk + 1
               kin(ngk) = rb - dgap; kout(ngk) = rb + dgap; krep(ngk) = rb + drep
            end if
         end do
         call ref_gaps_gen(0.0_DP, NB + 1, NB + 1, mass, xh, yh)
         call get_gaps(ngl, ain, aout, arep)
         if (lnear) then
            nskip = nskip + 1
            cycle
         end if
         if (ngl /= ngk) then
            nmis = nmis + 1
            cycle
         end if
         do j = 1, ngk
            maxgap = max(maxgap, abs(kin(j) - ain(j)) / aout(j), abs(kout(j) - aout(j)) / aout(j), &
                         abs(krep(j) - arep(j)) / arep(j))
         end do
         do j = 1, 20
            call random_number(x)
            po = 0.3_DP * 10**(2*x(1))
            f_l = ref_gaps_replu(-1, po)
            f_k = 1.0_DP
            ! On LIPAD's own edges, since the edges themselves are compared above
            if (ngl > 0) f_k = minval(lipad_kernel_gas_gap_eta_factor(po, aout(1:ngl), arep(1:ngl)))
            maxeta = max(maxeta, abs(f_k - f_l))
         end do
      end do
      write(*,'(a,es10.3,a,es10.3,a,i0,a,i0,a)') '10. gaps_gen/gaps_replu: max rel diff of edges = ', maxgap, &
         '; max abs diff of eta factor = ', maxeta, '; ', nmis, ' mismatched gap counts (', nskip, ' trials at threshold)'
      call check((maxgap < 1e-3_DP) .and. (maxeta < 1e-12_DP) .and. (nmis == 0))
   end block

   ! 11. Self-gravity of the tracer disk by the particle-mesh method: LIPAD's pm_kick, replayed with its own fill_mbin_pm,
   ! getpo_pm and getar_pm on the kernels' grid and Green's function, against the kernels, for random grids and random
   ! sets of tracers and sub-embryos (some off the grid). Sub-embryos feel the tracers; each tracer feels the tracers and
   ! sub-embryos, with its own mass moved to each of the two radii of the difference.
   block
      interface
         subroutine ref_pm_set(uin0, du0, n, ucent0, greenin)
            integer :: n
            real(8) :: uin0, du0, ucent0(*), greenin(n, n)
         end subroutine
         subroutine ref_fill_mbin_pm(sign, mass, u, mbpm, iuml, iumu)
            integer :: iuml, iumu
            real(8) :: sign, mass, u, mbpm(*)
         end subroutine
         subroutine ref_getpo_pm(u, mbpm, iuml, iumu, potip)
            integer :: iuml, iumu
            real(8) :: u, mbpm(*), potip
         end subroutine
         subroutine ref_getar_pm(xb, yb, iuml, iumu, mbpm, ar)
            integer :: iuml, iumu
            real(8) :: xb, yb, mbpm(*), ar
         end subroutine
      end interface
      integer, parameter :: NREF = 500, NTR = 300, NSUB = 6
      real(DP), allocatable :: ucent(:), po(:), scl(:), sqrpoi(:), gt(:), green(:, :), mb(:), pot_tr(:), pot_all(:)
      real(DP) :: mbpm(NREF), xb(NTR + NSUB), yb(NTR + NSUB), gm(NTR + NSUB), ui(NTR + NSUB), ar_k(NTR + NSUB)
      real(DP) :: ar_l(NTR + NSUB), rmin, rmax, uin, du, rb, phi, po1, po2, pot1, pot2, xl, yl, u, maxdiff, armax
      integer :: n, nphi, j, iuml, iumu, itrial

      maxdiff = 0
      do itrial = 1, 40
         call random_number(x)
         n = 20 + int(380 * x(1))
         rmin = 0.3_DP + 0.7_DP * x(2); rmax = 20 + 40 * x(3)
         uin = log(rmin); du = log(rmax / rmin) / n
         nphi = max(1, int((0.5_DP + 1.5_DP * x(4)) * TWOPI / du))
         allocate(ucent(0:n+1), po(n), scl(n), sqrpoi(n), gt(0:n-1), green(n, n), mb(n), pot_tr(n), pot_all(n))
         call lipad_kernel_pm_grid(uin, du, ucent, po, scl, sqrpoi)
         call lipad_kernel_pm_green(du, nphi, gt)
         do j = 1, n
            do i = 1, n
               green(i, j) = gt(abs(i - j))
            end do
         end do
         call ref_pm_set(uin, du, n, ucent(1:n), green)

         ! Tracers (1:NTR) and sub-embryos, some just off the grid
         do j = 1, NTR + NSUB
            call random_number(x)
            rb = rmin * (rmax / rmin)**(-0.05_DP + 1.1_DP * x(1))
            phi = TWOPI * x(2)
            xb(j) = rb * cos(phi); yb(j) = rb * sin(phi)
            ui(j) = log(sqrt(xb(j)**2 + yb(j)**2))
            gm(j) = GMSUN * 1e-9_DP * 10**(2 * x(3))
            if (j > NTR) gm(j) = gm(j) * 1e3_DP
         end do

         ! LIPAD (pm_kick)
         mbpm(:) = 0; iuml = n + 1; iumu = 0
         do j = 1, NTR
            call ref_fill_mbin_pm(1.0_DP, gm(j), ui(j), mbpm, iuml, iumu)
         end do
         ar_l(:) = 0
         do j = NTR + 1, NTR + NSUB
            rb = sqrt(xb(j)**2 + yb(j)**2)
            if ((rb < po(1)) .or. (rb > po(n))) cycle
            call ref_getar_pm(xb(j), yb(j), iuml, iumu, mbpm, ar_l(j))
         end do
         do j = NTR + 1, NTR + NSUB
            call ref_fill_mbin_pm(1.0_DP, gm(j), ui(j), mbpm, iuml, iumu)
         end do
         do j = 1, NTR
            rb = sqrt(xb(j)**2 + yb(j)**2)
            if ((rb < po(1)) .or. (rb > po(n))) cycle
            call ref_fill_mbin_pm(-1.0_DP, gm(j), ui(j), mbpm, iuml, iumu)
            xl = xb(j) / PM_DELTAPO; yl = yb(j) / PM_DELTAPO
            po1 = sqrt(xl**2 + yl**2); u = log(po1)
            call ref_fill_mbin_pm(1.0_DP, gm(j), u, mbpm, iuml, iumu)
            call ref_getpo_pm(u, mbpm, iuml, iumu, pot1)
            call ref_fill_mbin_pm(-1.0_DP, gm(j), u, mbpm, iuml, iumu)
            xl = xb(j) * PM_DELTAPO; yl = yb(j) * PM_DELTAPO
            po2 = sqrt(xl**2 + yl**2); u = log(po2)
            call ref_fill_mbin_pm(1.0_DP, gm(j), u, mbpm, iuml, iumu)
            call ref_getpo_pm(u, mbpm, iuml, iumu, pot2)
            call ref_fill_mbin_pm(-1.0_DP, gm(j), u, mbpm, iuml, iumu)
            ar_l(j) = -(pot2 - pot1) / (po2 - po1)
            call ref_fill_mbin_pm(1.0_DP, gm(j), ui(j), mbpm, iuml, iumu)
         end do

         ! Kernels
         mb(:) = 0
         do j = 1, NTR
            call lipad_kernel_pm_deposit(1.0_DP, gm(j), ui(j), uin, du, ucent, scl, mb)
         end do
         call lipad_kernel_pm_potential(gt, sqrpoi, mb, pot_tr)
         ar_k(:) = 0
         do j = NTR + 1, NTR + NSUB
            rb = sqrt(xb(j)**2 + yb(j)**2)
            if ((rb < po(1)) .or. (rb > po(n))) cycle
            ar_k(j) = lipad_kernel_pm_radial_accel(xb(j), yb(j), 0.0_DP, 0.0_DP, uin, du, ucent, scl, sqrpoi, gt, pot_tr)
         end do
         do j = NTR + 1, NTR + NSUB
            call lipad_kernel_pm_deposit(1.0_DP, gm(j), ui(j), uin, du, ucent, scl, mb)
         end do
         call lipad_kernel_pm_potential(gt, sqrpoi, mb, pot_all)
         do j = 1, NTR
            rb = sqrt(xb(j)**2 + yb(j)**2)
            if ((rb < po(1)) .or. (rb > po(n))) cycle
            ar_k(j) = lipad_kernel_pm_radial_accel(xb(j), yb(j), gm(j), ui(j), uin, du, ucent, scl, sqrpoi, gt, pot_all)
         end do

         armax = maxval(abs(ar_l))
         if (armax > 0) maxdiff = max(maxdiff, maxval(abs(ar_k - ar_l)) / armax)
         deallocate(ucent, po, scl, sqrpoi, gt, green, mb, pot_tr, pot_all)
      end do
      write(*,'(a,es10.3)') '11. pm_kick (fill_mbin_pm/getpo_pm/getar_pm): max diff of radial force / max force = ', maxdiff
      call check(maxdiff < 1e-10_DP)
   end block

   ! 12. Gas-assisted (Bondi) capture radius of pebbles: the kernel, kept between the body's radius and its Hill radius as
   ! lipad_util_bondi_radius does, against LIPAD's bondi_rpl_tr, the explicit-argument twin of bondi_rpl, over relative
   ! speeds, masses and stopping times that span the settling regime, its cutoff and both limits; also whether the
   ! capture counts as a gas-assisted one. LIPAD writes the exponent 0.65 and the margin 1.0001 as default-real
   ! constants, which put it 4e-7 from the kernel; the reference is compiled with default reals promoted to double
   block
      interface
         real(8) function bondi_rpl_tr(vr, mpl, rpl, rhill, tstopgl, ofreq, latm)
            real(8) :: vr, mpl, rpl, rhill, tstopgl, ofreq
            logical :: latm
         end function
      end interface
      real(DP), parameter :: RS = 1.0001_DP
      real(DP) :: gm, vrel, ts, rpl, rhl, rc_l, rc_k, ofreq
      logical :: latm_l, latm_k
      integer :: nlatm, nmid
      maxrel = 0; nlatm = 0; nmid = 0
      do k = 1, NTRIAL
         call random_number(x)
         gm = GMSUN * 10**(-10 + 6*x(1))           ! 1e-10 to 1e-4 solar masses
         vrel = 2*PI * 10**(-4 + 2*x(2))           ! 1e-4 to 1e-2 of the circular speed at 1 AU
         ts = 10**(-5 + 4*x(3))                    ! stopping times from 1e-5 to 0.1 yr
         rpl = (gm / GMSUN)**THIRD * 4.6e-3_DP * 10**(x(4) - 0.5_DP)
         rhl = (gm / (3 * GMSUN))**THIRD
         ofreq = 2*PI
         latm_l = .false.
         rc_l = bondi_rpl_tr(vrel, gm, rpl, rhl, ts, ofreq, latm_l)
         rc_k = min(max(lipad_kernel_bondi_radius(gm, vrel, ts), rpl), rhl)
         latm_k = (rc_k >= RS * rpl)
         maxrel = max(maxrel, abs(rc_k - rc_l) / rc_l)
         if (latm_k .neqv. latm_l) nlatm = nlatm + 1
         if ((rc_k > rpl) .and. (rc_k < rhl)) nmid = nmid + 1
      end do
      write(*,'(a,es10.3,a,i0,a,i0,a,i0)') '12. bondi_rpl_tr: max rel diff = ', maxrel, '; latm mismatches = ', nlatm, &
                                           '; unclamped cases = ', nmid, ' of ', NTRIAL
      call check((maxrel < 1e-13_DP) .and. (nlatm == 0) .and. (nmid > NTRIAL / 10))
   end block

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
