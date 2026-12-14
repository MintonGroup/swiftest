c
c     Extracted from LIPAD (swift_lipadBC.f, lines 15264-15313) unchanged apart from
c     line endings (CRLF to LF): LIPAD, the Lagrangian Integrator for Planetary
c     Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c
      real*8 function bondi_rpl_tr(vr,mpl,rpl,rhill,tstopgl,ofreq,latm)

      include 'swift.inc'
      include 'BONDI.v4.inc'

      real*8 RS
      parameter(RS=1.0001)

c...  Inputs Only: 
      integer ip1,ip2
      real*8 vr,rhill,mpl,tstopgl,rpl,ofreq

c...  Inputs and Outputs: 
      logical latm

c...  Internals
      real*8 rbondi,tbondi,rcap,ratt,rlim,taus

c-----
c...  Executable code 

      if(tstopgl.gt.(1.0d0/(TINY*TINY))) then 
         bondi_rpl_tr = rpl
         return               !!!!!   < ========  NOTE   !!!!!!!!!!!! 
      endif

      rbondi = mpl / vr**2
      tbondi = rbondi/vr

      ratt = tstopgl/tbondi
      rcap = sqrt(4.0d0*tstopgl*rbondi*vr) *
     $     exp(-1.0d0*(ratt/4.0d0)**0.65)

      if(rcap.lt.rpl) rcap = rpl
 
      taus = tstopgl*ofreq
      rlim = rhill

      if(rcap.gt.rlim) rcap = rlim

      if(rcap.ge.(RS*rpl)) then
         latm = .true.
      else
         latm = .false.
      endif

      bondi_rpl_tr = rcap
      
      return
      end
