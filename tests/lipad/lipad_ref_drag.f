c
c     Extracted from LIPAD (swift_lipadBC.f, lines 4867-4919) unchanged apart from
c     line endings (CRLF to LF): LIPAD, the Lagrangian Integrator for Planetary
c     Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c
      real*8 function dragcoef(po,vrel,den,rsmall)

      include 'swift.inc'
      include 'DRAG1.v3.inc'

      real*8 SQRT2GAM
      parameter(SQRT2GAM = 1.67d0)    ! sqrt(2*gamma)

      real*8 po,vrel,den,rsmall
      real*8 ma, kn, re, cdr1, cdr2, powl

c-----
c...  Executable code

      if(rsmall.lt.0.0d0) then
         write(*,*) 'ERROR #38 - in dragcoef'
         write(*,*) '   rsmall < 0!'
         call util_exit(1)
      endif

      powl = 1.5d0 - flarpow
      ma = vrel*(po**powl)/( PI * SQRT2GAM * zscale1)  !   mid-plane Mach number: assumes AU and YRs
                                                       !   OK everywhere because t is not f(z).
c      ma = 3.32126045d0*vrel*(po**0.25d0)   !   Mach number: assumes AU and YRs

      if((den*rsmall).eq.0.0d0) then  ! Don't know what else to do
         dragcoef = 0.0d0               ! <======== NOTE !!!!!
         return
      endif
      kn = 8.85d-15/(den*rsmall)  !    Knudsen number
c      kn = 1.1097308d-6/(den*rcomet)  !    Knudsen number

      re = 4.4488239d0*ma/kn    !Reynolds number

      if (ma.ge.1.d0) then
         cdr1 = 2.0d0
      else
         if (re.gt.1.d3) then
            cdr1 = 0.44d0 + 1.56d0*ma*ma
         else
            cdr1 = 2.0d0*ma*ma + (1.0d0-ma*ma)*
     &           (24.d0*(1.0d0+0.15d0*(re**0.687d0))/re)
         endif
      endif
c      cdr2 = 3.44d0/(ma**1.1d0) + 2.0d0
      cdr2 = 3.5965d0/ma
      dragcoef = min(cdr1,cdr2)

      return
      end

c------------------------------------------------

