c
c     Extracted from LIPAD (swift_lipadBC.f, lines 15965-16044) unchanged apart from
c     line endings, the name (ref_gaps_gen, so as not to clash with the stubs in
c     lipad_ref_stubs.f that switch gaps off for a_drag1), and the declaration of
c     the gap common block in place of the missing include file GAPS.v3.inc.
c     LIPAD, the Lagrangian Integrator for Planetary Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), is distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c
      subroutine ref_gaps_gen(t,nbod,nbodm,mass,xh,yh)

      include 'swift.inc'
      include 'DRAG1.v3.inc'
      integer ngaps
      real*8 agapin(NTPMAX),agapout(NTPMAX),agaprepul(NTPMAX),alphagap
      logical lisgap(NTPMAX),lgaps,lgrepul,lgedamp
      common/refgaps/agapin,agapout,agaprepul,alphagap,ngaps,lisgap,
     &     lgaps,lgrepul,lgedamp

      real*8 GAMSQR
      parameter(GAMSQR=1.183d0)

c...  Inputs Only: 
      integer nbodm,nbod
      real*8 t,mass(NTPMAX),xh(NTPMAX),yh(NTPMAX)

c...  Outputs: NONE

c...  Internals
      integer i
      real*8 po,znaught,ofreq,q,vc,capr,test
      real*8 dela,cs,rhill,height,delrep

cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c      logical gaps_test
c      real*8 gaps_replu
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

c-----
c...  Executable code 

      ngaps = 0
      do i=2,nbod
         lisgap(i) = .false.
      enddo

      if(deng0.le.0.0d0)  return                 !  < ===== NOTE !!!!!

      do i=2,nbodm
         po = sqrt(xh(i)**2 + yh(i)**2)
         if( (po.lt.rgi) .or. (po.gt.rgf) ) cycle

         znaught = zscale1 * (po**flarpow) !scale height (Hayashi et al.)
         height = znaught/sqrt(2.0d0)
         ofreq = sqrt(mass(1)) / po**1.5d0
         cs = GAMSQR * height * ofreq ! sound speed (AU/yr)

         q = mass(i)/mass(1)

         vc =  sqrt(mass(1)/po)
         capr = (vc/cs)**2/alphagap
         rhill = po * (q/3.0d0)**(1.0d0/3.0d0)
         test = 0.75d0*height/rhill + 50.0d0/(q*capr)

         if(test.lt.1.0d0) then
            ngaps = ngaps + 1
            dela = 0.29d0 * (q**(2.0d0/3.0d0)) *
     &           (capr**(1.0d0/3.0d0)) * po
            agapin(ngaps) = po - dela
            agapout(ngaps) = po + dela
            lisgap(i) = .true.

c....       repulsive edge
            delrep =  0.8265168d0 * po * sqrt(q*po/height) /
     &           (alphagap)**0.25
            agaprepul(ngaps) = po + delrep

c            write(*,*) "Here #GG80",i,agapout(ngaps),agaprepul(ngaps)

         endif
      enddo

cvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv
c      po = 1.0d0
c      do while(po.lt.20)
c         write(77,*) po,gaps_test(5,po),gaps_replu(5,po)
c         write(*,*) po,gaps_test(5,po),gaps_replu(5,po)
c         po = po + 0.1
c      enddo
c      stop
c^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
      return
      end

c
c     Extracted from LIPAD (swift_lipadBC.f, lines 16087-16134) unchanged apart from
c     line endings, the name (ref_gaps_replu, so as not to clash with the stubs in
c     lipad_ref_stubs.f that switch gaps off for a_drag1), and the declaration of
c     the gap common block in place of the missing include file GAPS.v3.inc.
c     LIPAD, the Lagrangian Integrator for Planetary Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), is distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c
      real*8 function ref_gaps_replu(id,po)

      include 'swift.inc'
      integer ngaps
      real*8 agapin(NTPMAX),agapout(NTPMAX),agaprepul(NTPMAX),alphagap
      logical lisgap(NTPMAX),lgaps,lgrepul,lgedamp
      common/refgaps/agapin,agapout,agaprepul,alphagap,ngaps,lisgap,
     &     lgaps,lgrepul,lgedamp

c...  Inputs Only: 
      integer id
      real*8 po

c...  Outputs: NONE

c...  Internals
      integer i
      real*8 feta,fetal,rr,rlim

c-----
c...  Executable code 

      if( (ngaps.eq.0) .or. (.not.lgaps) .or. (.not.lgrepul)) then
         ref_gaps_replu = 1.0d0
         return                 ! <==== Note
      endif

      if(id.gt.0) then  !   If not we already know that the object does not open a gap
         if(lisgap(id)) then
            ref_gaps_replu = 1.0d0
            return              ! <==== Note
         endif
      endif

      feta = 1.0
      do i=1,ngaps
         rr = 0.5*(po-agapout(i)) / (agaprepul(i)-agapout(i)) 
         if( (rr.gt.0.0d0) .and. (rr.lt.1.0d0)) then
            fetal = 6.0d0*(rr**2) - 4.0d0*(rr**3) -1
            if(abs(fetal).gt.1.0d0) then
               write(*,*) 'ERROR #63: in gaps_replu'
               write(*,*) fetal,rr,po
               write(*,*) i,agapout(i),agaprepul(i)
               call util_exit(1)
            endif
            feta = min(feta,fetal)
         endif
      enddo
      ref_gaps_replu = feta

      return
      end

c
c     Test helpers (not from LIPAD): set the gap switches and read the gaps back.
c
      subroutine set_gaps(alpha,lrep)
      include 'swift.inc'
      integer ngaps
      real*8 agapin(NTPMAX),agapout(NTPMAX),agaprepul(NTPMAX),alphagap
      logical lisgap(NTPMAX),lgaps,lgrepul,lgedamp
      common/refgaps/agapin,agapout,agaprepul,alphagap,ngaps,lisgap,
     &     lgaps,lgrepul,lgedamp
      real*8 alpha
      logical lrep
      lgaps = .true.
      lgrepul = lrep
      lgedamp = .true.
      alphagap = alpha
      return
      end

      subroutine get_gaps(n,ain,aout,arep)
      include 'swift.inc'
      integer ngaps
      real*8 agapin(NTPMAX),agapout(NTPMAX),agaprepul(NTPMAX),alphagap
      logical lisgap(NTPMAX),lgaps,lgrepul,lgedamp
      common/refgaps/agapin,agapout,agaprepul,alphagap,ngaps,lisgap,
     &     lgaps,lgrepul,lgedamp
      integer n,i
      real*8 ain(*),aout(*),arep(*)
      n = ngaps
      do i=1,n
         ain(i) = agapin(i)
         aout(i) = agapout(i)
         arep(i) = agaprepul(i)
      enddo
      return
      end
