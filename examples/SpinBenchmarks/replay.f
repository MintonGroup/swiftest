c Feed heliocentric states to the original Broz spin step, one tracer.
c Run in test_10m_3_ye_yorp_coll so yorp.in locates its coefficient files.
      program replay
      include 'swift.inc'
      include 'yarko/spin.inc'
      include 'yarko/yarko.inc'
      include 'yarko/yorp.inc'
      integer ntp, istat(NTPMAX,NSTAT), i, ns
      real*8 mass(NPLMAX), x(NTPMAX,6), dt, dtout, t
      ntp = 0
      call io_init_yorp('yorp.in',ntp,dt,dtout)
      if (fg_id(1).ne.160) stop 1
      read(*,*) ns,dt,mass(1),R(1),rho_bulk(1),omega(1),s(:,1)
      istat = 0
      is_forward = .true.
      do i=1,ns
         read(*,*) x(1,:)
         t = i*dt
         call yorp_evolve(t,1,dt,mass,x(1,1),x(1,2),x(1,3),
     :         x(1,4),x(1,5),x(1,6),istat)
         write(*,'(A,4ES26.17)') 'SPIN ', omega(1),s(:,1)
      end do
      end
