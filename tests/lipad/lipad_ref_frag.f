c
c     Extracted from LIPAD (swift_lipadBC.f, lines 5349-5499) unchanged apart from
c     line endings (CRLF to LF): LIPAD, the Lagrangian Integrator for Planetary
c     Accretion and Dynamics by
c     Harold F. Levison, Martin J. Duncan, and Edward Thommes
c     (Levison, Duncan & Thommes 2012, AJ 144, 119), distributed under the
c     GNU General Public License version 3. Used only as a reference by
c     verify_lipad_kernels.f90; it is not part of the Swiftest library.
c
        subroutine size_getmdist(p1,mlr,mlf,mfrag)
c        Given p,mlr and mlf, first determines total mass in fragments
c        mftot, then mass of smallest and fragment msf
c        of fragments assuming there's one body of mass mlf 
c        in the distribution. 
c        Finally uses rannum (which is passed in) between 0. and 1. 
c        to determine and return fragment mass mfrag
c        Author: MJD July,2009

      include 'swift.inc'

c..Input vbles
        real*16 p1,mlr,mlf,rannum
c..Output vbles
        real*16 mfrag
c..Internal vbles
        real*16 mftot,p11,p12,ip11,ip12,capk1,mbrk
        real*16 q2,p2,p21,p22,ip21,ip22,capk2,brak,rbrk
        real*16 part1,part2,part3,comb
        real*8 grnd_MT

c-----
c...  Executable code 

        mftot = 1.0d0 - mlr

c        write(*,*) 'Here #SD0',p1,mlf,mftot

        p11 = p1 + 1.0q0
        ip11 = 1.d0/p11
        p12 = p1 + 2.0q0
        ip12 = 1.d0/p12

        q2 = -2.5q0     !  Note constant
        p2 = (q2/3.d0) - 1.d0
        p21 = p2 + 1.0q0
        ip21 = 1.d0/p21
        p22 = p2 + 2.0q0
        ip22 = 1.d0/p22

c       msf = mlf * (( 1.d0 + (p2*mftot)/(p1*mlf))**ip2)
c       write(*,*) 'Here #SD10',msf
c	entot = (msf/mlf)**p1
c	mfrag = msf * (rannum**ip1)

        capk1 = -p11 / (mlf**p11)
c        msf = (-1.0q0*p12*mftot/capk1)**ip12
        if(capK1.le.0.0d0) then
           mfrag = 0.0d0     
           return             ! < ===== NOTE 
        endif

        brak = ip22 - ip12
        mbrk = (mftot/(brak*capk1))**ip12
        if(mbrk.le.0.0d0) then
           mfrag = 0.0d0     
           return             ! < ===== NOTE 
        endif
        capk2 = capk1 * (mbrk**(p1-p2))
        if(capk2.le.0.0d0) then
           mfrag = 0.0d0     
           return             ! < ===== NOTE 
        endif

c        write(*,*) 'Here #SD20',capk1
c        write(*,*) 'Here #SD21',mbrk,mftot,brak,ip12,p1,p2
c        write(*,*) 'Here #SD22',capk2
        
        rbrk = -capk1 * (mbrk**p12) / (p12*mftot)
c        write(*,*) 'Here #SD30',rbrk

        mfrag = 2.0 * mlf
        do while(mfrag.gt.mlf)
c           write(*,*) 'Here #SD40'
           rannum = grnd_MT()
           if(rbrk.ge.rannum) then
              mfrag = (-1.0q0*p12*rannum*mftot/capk1)**ip12
           else
              part1 = mbrk**p22
              part2 = capk1 * p22 * (mbrk**p12) / (capk2*p12)
              part3 = p22 * rannum * mftot / capk2
              comb = part1-part2-part3

              if((comb).ge.0.0q0) then
                 mfrag = (comb)**ip22
              else if(comb.ge.(-1.0q0*TINY)) then
                 mfrag = 0.0q0
              else
                 write(*,*) 'Error #13 - in size_getmdist'
                 write(*,*) '        ',p1,p2
                 write(*,*) '        ',mlf,mbrk
                 write(*,*) '        ',capk1,capk2
                 write(*,*) '        ',brak,mftot
                 write(*,*) '        ',rannum
                 write(*,*) '        ',part1
                 write(*,*) '        ',part2
                 write(*,*) '        ',part3
                 call util_exit(1) ! <==== Note !!
              endif

           endif
c           write(*,*) 'Here #SD40',mfrag
        enddo

	return
	end ! size_getmdist
c
c**********************************************************************
        subroutine size_fragparam(qdqstar,mlr,mlf,qpow)
c         Given Q/Q*, returns mass of largest remnant mlr,
c         mass of largest fragment mlf (both in units
c         of MTOT - i.e. sum of masses of colliding bodies)
c         and fragment power law qpow.
c         The total mass in fragments as defined by Morby
c         is (1. - mlr) where mlr is mass of largest REMNANT
c         (in units of MTOT), and mlr can be zero for
c         sufficiently energetic collisions.
c         Thus the largest FRAGMENT in Morby's notation is the SECOND
c         largest "piece" from the collision and has mass mlf.
c        Author: MJD July,2009

        implicit none
c..Input vbles
        real*16 qdqstar
c..Output vbles
        real*16 mlr,mlf,qpow
c..Internal vbles
        real*16 fac
c-----
c...  Executable code 

c First uses eqs 10 and 11 of Morby's paper to get mlr
        fac = (qdqstar - 1.d0)
        if (qdqstar.le.1.d0) then
          mlr = 0.5d0*(1.d0 - fac)
        else
          mlr = 0.5d0 - 0.35d0*fac
        endif
        if (mlr.lt.0.d0) mlr =0.d0

c Now use eqs 12 and 13 to get mlf and qpow
        mlf = 8.d-3 * qdqstar * exp(-((0.25*qdqstar)**2))
        qpow = -10.0 + 7.0*(qdqstar**0.4)*exp(-qdqstar/7.0)
c Ensure that mlr is set to zero if mlr < mlf
        if(mlr.lt.mlf) mlr = 0.d0
c Ensure that qpow remains safely below -3.0
        if(qpow.gt.-3.1d0) qpow =-3.1d0
        return
        end ! size_fragparam

c---------------------------------------------------------------------
