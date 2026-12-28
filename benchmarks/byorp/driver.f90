! Isolated planar validation driver for Cuk & Nesvorny (2010), Figs. 10-11.
! The artificial regolith term belongs to this experiment only.
program byorp_validation
   use swiftest
   implicit none
   class(swiftest_nbody_system), allocatable :: sys
   class(swiftest_storage), allocatable :: history
   type(swiftest_parameters) :: p
   integer(I8B) :: step, last
   real(DP) :: damping, r, a, ecc, psi, mu, h
   character(64) :: arg

   call get_command_argument(1, arg)
   read(arg, *) damping
   call p%set_integrator(INT_WHM)
   p%display_style = "QUIET"
   call p%read_in("param.yaml")
   p%iloop = 0
   call swiftest_util_setup_construct_system(sys, p)
   call sys%initialize(history, p)
   sys%t = 0.0_DP
   call swiftest_figure_start(sys, p)
   if (sys%pl%nbody /= 1 .or. .not. p%lbyorp) error stop "Expected a BYORP binary"
   mu = sys%cb%Gmass + sys%pl%Gmass(1)
   last = nint(p%tstop/p%dt, kind=I8B)
   open(20, file="orbit.txt", status="replace")
   associate(x => sys%pl%rh(:,1), v => sys%pl%vh(:,1), q => sys%pl%attitude(:,1))
      do step = 0, last
         r = norm2(x)
         if (mod(step, int(p%istep_out, I8B)) == 0 .or. r < 1.4_DP .or. step == last) then
            a = 1.0_DP / (2.0_DP/r - dot_product(v,v)/mu)
            h = x(1)*v(2) - x(2)*v(1)
            ecc = norm2([h*v(2), -h*v(1)]/mu - x(:2)/r)
            psi = 2*atan2(q(4), q(1)) - atan2(x(2), x(1))
            write(20,'(6es25.16)') sys%t, a, ecc, atan2(sin(psi),cos(psi))*RAD2DEG, r, sys%pl%rot(3,1)*DEG2RAD
         end if
         if (r < 1.4_DP .or. step == last) exit
         p%iloop = step + 1
         if (damping > 0) call damp(0.5_DP*p%dt)
         call sys%step(p, sys%t, p%dt)
         if (damping > 0) call damp(0.5_DP*p%dt)
      end do
   end associate
   close(20)
contains
   subroutine damp(dt)
      ! With orbit fixed the spin relaxes exponentially toward n, Section 4.4.
      real(DP), intent(in) :: dt
      real(DP) :: sma, mean_motion, rate, dw, impulse
      associate(x => sys%pl%rh(:,1), v => sys%pl%vh(:,1), w => sys%pl%rot(3,1))
         sma = 1.0_DP/(2.0_DP/norm2(x) - dot_product(v,v)/mu)
         if (sma <= 0) error stop "Unbound orbit"
         mean_motion = RAD2DEG*sqrt(mu/sma**3)
         rate = damping*(3.0_DP/sma)**3
         dw = (mean_motion-w)*(1.0_DP-exp(-rate*dt))
         w = w + dw
         ! Return the spin impulse to the relative orbit using the reduced mass.
         impulse = -sys%pl%Ip(3,1)*sys%pl%radius(1)**2 * dw*DEG2RAD * mu/sys%cb%Gmass
         v(:2) = v(:2) + impulse * [-x(2), x(1)]/dot_product(x,x)
         call sys%mark_state_changed(p, lpositions=.false.)
      end associate
   end subroutine damp
end program byorp_validation
