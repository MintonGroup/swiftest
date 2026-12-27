! Branch-free elementary functions for the polyhedron field (body_shape_field.f90), included into the contains section of
! its submodule. Each is declared `omp declare simd`, so the compiler also makes a vector version of it, which the
! vectorized loops call. Their arguments have the value attribute: Fortran passes arguments by reference, and gfortran's
! vector versions of a function with reference arguments take each lane's value as an address (wrong results, no
! error). They are kept out of line: inlined, their selections (merge) become branches that the vectorizer cannot take,
! while their vector versions are branch-free. gfortran turns a loop's calls of the intrinsic log or atan2 into calls of
! vector versions only where a vector math library is declared to it (glibc's libmvec on Linux); none is on macOS.
!
! The algorithms and coefficients are those of fdlibm (e_log.c, s_atan.c), with the branches on the argument's range
! replaced by selections (merge), and the special cases (zero, negative, subnormal, infinite and NaN arguments) left out:
! the kernels call them only with positive, finite, normal arguments.
!
! ====================================================
! Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
!
! Developed at SunPro, a Sun Microsystems, Inc. business.
! Permission to use, copy, modify, and distribute this
! software is freely granted, provided that this notice
! is preserved.
! ====================================================

   elemental function vm_log(x) result(y)
      !! author: David A. Minton
      !!
      !! Natural logarithm of a positive, finite, normal x (fdlibm e_log.c, both of its main paths computed and one selected)
      implicit none
      !$omp declare simd(vm_log) notinbranch
      !GCC$ ATTRIBUTES noinline :: vm_log
      real(DP), value      :: x !! Argument
      real(DP)             :: y !! ln(x)
      real(DP), parameter :: LN2_HI = 6.93147180369123816490e-01_DP, LN2_LO = 1.90821492927058770002e-10_DP
      real(DP), parameter :: LG1 = 6.666666666666735130e-01_DP, LG2 = 3.999999999940941908e-01_DP, &
                             LG3 = 2.857142874366239149e-01_DP, LG4 = 2.222219843214978396e-01_DP, &
                             LG5 = 1.818357216161805012e-01_DP, LG6 = 1.531383769920937332e-01_DP, &
                             LG7 = 1.479819860511658591e-01_DP
      integer(I8B), parameter :: MANT = int(z'000FFFFFFFFFFFFF', I8B), ONE_EXP = int(z'3FF0000000000000', I8B), &
                                 NORM_ADD = int(z'00095F6400000000', I8B), NORM_BIT = int(z'0010000000000000', I8B)
      integer(I8B) :: hx, m, i, hm
      real(DP) :: f, s, z, w, r, hfsq, dk, xn, y_mid, y_low

      hx = transfer(x, hx)
      m = iand(hx, MANT)
      ! x = 2**k * xn with xn in [sqrt(2)/2, sqrt(2))
      i = iand(m + NORM_ADD, NORM_BIT)
      xn = transfer(ior(m, ieor(i, ONE_EXP)), xn)
      dk = real(ishft(hx, -52) - 1023_I8B + ishft(i, -52), DP)
      f = xn - 1.0_DP
      s = f / (2.0_DP + f)
      z = s * s
      w = z * z
      r = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7))) + w * (LG2 + w * (LG4 + w * LG6))
      hfsq = 0.5_DP * f * f
      y_mid = dk * LN2_HI - ((hfsq - (s * (hfsq + r) + dk * LN2_LO)) - f)
      y_low = dk * LN2_HI - ((s * (f - r) - dk * LN2_LO) - f)
      ! fdlibm takes the first form for the high 20 bits of the mantissa in [0x6147a, 0x6b851]
      hm = ishft(m, -32)
      y = merge(y_mid, y_low, hm >= int(z'6147a', I8B) .and. hm <= int(z'6b851', I8B))
   end function vm_log


   elemental function vm_log_ratio(t) result(y)
      !! author: David A. Minton
      !!
      !! $\ln((1 + t) / (1 - t)) = 2 \tanh^{-1} t$ for $0 \le t < 1$. With $s = t$ this is fdlibm's $\ln(1 + f) = 2 s + s R(s^2)$,
      !! whose polynomial R holds for $s \le 0.1716$: there it is used directly, which keeps the full relative accuracy of
      !! small t (far from an edge), where forming $(1 + t) / (1 - t)$ would round away the bits of $2 t$. Above, vm_log of
      !! the ratio.
      implicit none
      !$omp declare simd(vm_log_ratio) notinbranch
      !GCC$ ATTRIBUTES noinline :: vm_log_ratio
      real(DP), value      :: t !! Argument, $0 \le t < 1$
      real(DP)             :: y !! $\ln((1 + t) / (1 - t))$
      real(DP), parameter :: LG1 = 6.666666666666735130e-01_DP, LG2 = 3.999999999940941908e-01_DP, &
                             LG3 = 2.857142874366239149e-01_DP, LG4 = 2.222219843214978396e-01_DP, &
                             LG5 = 1.818357216161805012e-01_DP, LG6 = 1.531383769920937332e-01_DP, &
                             LG7 = 1.479819860511658591e-01_DP
      real(DP), parameter :: T_SERIES = 0.1716_DP
      real(DP) :: z, w, r, ts, y_series, y_log

      ts = min(t, T_SERIES)
      z = ts * ts
      w = z * z
      r = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7))) + w * (LG2 + w * (LG4 + w * LG6))
      y_series = 2.0_DP * ts + ts * r
      ! Both forms are computed, and one selected: a function call inside merge lets the compiler branch around it,
      ! which stops the loop from vectorizing
      y_log = vm_log((1.0_DP + t) / (1.0_DP - t))
      y = merge(y_series, y_log, t <= T_SERIES)
   end function vm_log_ratio


   elemental function vm_atan2(y, x) result(a)
      !! author: David A. Minton
      !!
      !! Four-quadrant arctangent. The ratio of the smaller to the larger of |y| and |x| is in [0, 1], where fdlibm's
      !! s_atan.c reduces it about 0, 1/2 or 1 (`t' = (t - c) / (1 + c t)`, all three in one formula) before its odd
      !! polynomial; the octant is then restored. atan2(0, 0) = 0.
      implicit none
      !$omp declare simd(vm_atan2) notinbranch
      !GCC$ ATTRIBUTES noinline :: vm_atan2
      real(DP), value      :: y, x !! Ordinate and abscissa
      real(DP)             :: a    !! Angle in [-pi, pi]
      real(DP), parameter :: ATANHI_HALF = 4.63647609000806093515e-01_DP, ATANLO_HALF = 2.26987774529616870924e-17_DP, &
                             ATANHI_ONE  = 7.85398163397448278999e-01_DP, ATANLO_ONE  = 3.06161699786838301793e-17_DP
      real(DP), parameter :: AT0 = 3.33333333333329318027e-01_DP, AT1 = -1.99999999998764832476e-01_DP, &
                             AT2 = 1.42857142725034663711e-01_DP, AT3 = -1.11111104054623557880e-01_DP, &
                             AT4 = 9.09088713343650656196e-02_DP, AT5 = -7.69187620504482999495e-02_DP, &
                             AT6 = 6.66107313738753120669e-02_DP, AT7 = -5.83357013379057348645e-02_DP, &
                             AT8 = 4.97687799461593236017e-02_DP, AT9 = -3.65315727442169155270e-02_DP, &
                             AT10 = 1.62858201153657823623e-02_DP
      real(DP), parameter :: PIO2_HI = 1.57079632679489655800e+00_DP, PIO2_LO = 6.12323399573676603587e-17_DP
      real(DP), parameter :: PI_HI = 3.14159265358979311600e+00_DP, PI_LO = 1.22464679914735317720e-16_DP
      real(DP) :: ay, ax, big, small, t, c, hi, lo, xr, z, w, s1, s2
      logical :: lmid, lhigh

      ay = abs(y)
      ax = abs(x)
      big = max(ay, ax)
      small = min(ay, ax)
      t = small / merge(big, 1.0_DP, big > 0.0_DP)
      lmid = t >= 0.4375_DP   ! 7/16
      lhigh = t >= 0.6875_DP  ! 11/16
      c = merge(1.0_DP, merge(0.5_DP, 0.0_DP, lmid), lhigh)
      hi = merge(ATANHI_ONE, merge(ATANHI_HALF, 0.0_DP, lmid), lhigh)
      lo = merge(ATANLO_ONE, merge(ATANLO_HALF, 0.0_DP, lmid), lhigh)
      xr = (t - c) / (1.0_DP + c * t)
      z = xr * xr
      w = z * z
      s1 = z * (AT0 + w * (AT2 + w * (AT4 + w * (AT6 + w * (AT8 + w * AT10)))))
      s2 = w * (AT1 + w * (AT3 + w * (AT5 + w * (AT7 + w * AT9))))
      a = hi - ((xr * (s1 + s2) - lo) - xr)   ! atan(t), in [0, pi/4]
      a = merge((PIO2_HI - a) + PIO2_LO, a, ay > ax)
      a = merge((PI_HI - a) + PI_LO, a, x < 0.0_DP)
      a = sign(a, y)
   end function vm_atan2
