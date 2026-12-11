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

c
c     Extracted from LIPAD (swift_lipadBC.f, lines 4741-4857) unchanged apart from
c     line endings and the declaration of ldfast in place of the missing include
c     file DRAG5.inc. Gaps in the gas disk are switched off by the stubs of
c     gaps_test and gaps_replu in lipad_ref_stubs.f.
c
      subroutine a_drag1(iloop,time,msun,id,rpl,rsmall,x,y,z,vx,vy,vz,
     &     agasx,agasy,agasz)

      include 'swift.inc'
      include 'DRAG1.v3.inc'
c     DRAG5.inc is not distributed with LIPAD; it declares ldfast, the option to reuse
c     the gas quantities of the first substep. Only iloop = 1 is used here.
      logical ldfast
      parameter(ldfast=.false.)

c...  Inputs Only: 
      integer id,iloop
      real*8 msun,time,rpl
      real*8 x,y,z,rsmall
      real*8 vx,vy,vz,drsq

c...  Outputs:
      real*8 agasx,agasy,agasz

c...  Internals
      logical gaps_test
      real*8 gaps_replu
      integer i,j
      real*8 fac,po,znaught,den,eta,vkep,vc,vcx,vcy,vcz,rcomet,rcometn
      real*8 vrel2,vrel,dragc,gdrag,p1,p2
      real*8 dragcoef,toff,fac2,denf

      save den,eta,dragc,rcometn
!$OMP THREADPRIVATE(den,eta,dragc,rcometn) 

c-----
c...  Executable code 

      if(deng0.le.0.0d0) then
         agasx = 0.0d0
         agasy = 0.0d0
         agasz = 0.0d0
         return                 !  < ===== NOTE !!!!!
      endif

      fac=exp(-time/tgdecay)    !exponential decay
      if( (tglinear0.gt.0.0d0) .and. (time.gt.tglinear0)) then
         toff = time - tglinear0
         fac2 = 1.0d0 - toff/dtglinear
         if(fac2.le.0.0d0) then
            agasx = 0.0d0
            agasy = 0.0d0
            agasz = 0.0d0
            return              !  < ===== NOTE !!!!!
         endif
         fac = fac * fac2
c         write(*,*) 'Here #Lin 10.1',fac,fac2
c         write(88,*) 1,time,fac2
      endif

      po=sqrt(x*x + y*y)
      
      if( (po.lt.rgi) .or. (po.gt.rgf) .or. (deng0.lt.0.0d0) .or.
     &     gaps_test(id,po)  ) then
         agasx = 0.0d0
         agasy = 0.0d0
         agasz = 0.0d0
         return                 !  <==== Note !!!
      endif

      if((iloop.eq.1).or.(.not.ldfast)) then
             
         if(rsmall.le.0.0d0) then
            rcometn = rpl
            rcomet = rpl*1.49587d8 ! assumes AU and YRs
         else
            rcometn = rsmall
            rcomet = rsmall*1.49587d8 ! assumes AU and YRs
         endif
         dragc = 8.4423d-1/(rcomet*dcometcgs) ! (.375/(1.683d6*MSUN[AU,y]/1.49587d8)

c         Scale height of the gas (Hayashi and co.)
         znaught=zscale1*(po**flarpow) !scale height (Hayashi et al.)
             
c        Density follows power law model: po^(-gpower)*exp(-(z/z0)^2)
         den=deng0*(po**(-gpower)) *  exp(-z*z/(znaught*znaught))
         if(den.eq.0.0d0) then
            agasx = 0.0d0
            agasy = 0.0d0
            agasz = 0.0d0
            return              !  <==== Note !!!
         endif

c        Pressure of gas parameter eta (e.g.Kokubo and Ida )
         p1 = 2.0d0*flarpow - 2.0d0
         p2 = gpower - 2.0d0*flarpow + 3.0d0 
         eta = p2 * (zscale1**2) * (po**p1)/4.0d0 
         eta = eta * gaps_replu(id,po)     !   repulsive gap edges
      endif

      if(den.eq.0.0d0) then
         agasx = 0.0d0
         agasy = 0.0d0
         agasz = 0.0d0
         return                 !  <==== Note !!!
      endif

      vkep=sqrt(msun/sqrt(x**2 + y**2 + z**2))

c     Gas moves slower than Kepler velocity
      vc=vkep*(1.d0-eta)        !(Adachi et al.)
      vcx=-vc*y/po              !brakes vx
      vcy=vc*x/po               !brakes vy
      vrel2=(vx-vcx)*(vx-vcx) + (vy-vcy)*(vy-vcy) + vz*vz
      vrel=sqrt(vrel2)
      
      denf = den*fac
      gdrag = dragc*vrel2*denf * dragcoef(po,vrel,denf,rcometn)

      agasx = - gdrag * (vx-vcx)/vrel
      agasy = - gdrag * (vy-vcy)/vrel
      agasz = - gdrag * vz/vrel

      return
      end
