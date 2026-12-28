module bindings_module
   use iso_c_binding, only : c_char, c_null_char, c_int, c_double, c_int64_t
   use swiftest
   use arrow_io
   use elliptic
   use rigid_body
   implicit none
   contains

      subroutine bindings_c2f_string(c_string, f_string)
         implicit none
         ! Arguments
         character(len=1, kind=c_char),              intent(in)  :: c_string(*)
            !! Null-terminated C string
         character(len=:),             allocatable, intent(out) :: f_string
            !! Fortran string with the contents of c_string, without the null terminator
         ! Internals
         integer :: i
         character(len=STRMAX) :: tmp_string

         i=1
         tmp_string = ''
         do while(c_string(i) /= c_null_char .and. i <= STRMAX)
            tmp_string(i:i) = c_string(i)
            i=i+1
         end do

         if (i > 1) then
            f_string = trim(tmp_string)
         else
            f_string = ""
         end if

         return
      end subroutine bindings_c2f_string

      subroutine bindings_c_driver(c_integrator, c_param_file_name, c_display_style) bind(c, name="bindings_c_driver")
         implicit none
         character(kind=c_char), dimension(*), intent(in) :: c_integrator
            !! Null-terminated name of the integrator to use
         character(kind=c_char), dimension(*), intent(in) :: c_param_file_name
            !! Null-terminated name of the input parameter file
         character(kind=c_char), dimension(*), intent(in) :: c_display_style
            !! Null-terminated style of the terminal output display
         character(len=:), allocatable :: integrator, param_file_name, display_style

         call bindings_c2f_string(c_integrator, integrator)
         call bindings_c2f_string(c_param_file_name, param_file_name)
         call bindings_c2f_string(c_display_style, display_style)

         call swiftest_io_get_args(integrator, param_file_name, display_style, from_cli=.false.)
         call swiftest_driver(integrator, param_file_name, display_style)
      end subroutine bindings_c_driver


      subroutine bindings_orbel_el2xv(nbody, c_mu, c_a, c_e, c_inc, c_capom, c_omega, c_capm, &
                                      c_rx, c_ry, c_rz, c_vx, c_vy, c_vz) &
         bind(c, name="bindings_orbel_el2xv")
         !! author: David A. Minton
         !!
         !! Implements a bindings version of swiftest_orbel_el2xv to be called from Python via Cython
         implicit none
         ! Arguments
         integer(c_int), intent(in), value :: nbody !! The number of bodies
         type(c_ptr), intent(in), value :: c_mu !! The gravitational parameter G*(M+m)
         type(c_ptr), intent(in), value :: c_a !! The semi-major axis
         type(c_ptr), intent(in), value :: c_e !! The eccentricity
         type(c_ptr), intent(in), value :: c_inc !! The inclination
         type(c_ptr), intent(in), value :: c_capom !! The longitude of the ascending node
         type(c_ptr), intent(in), value :: c_omega !! The argument of periapsis
         type(c_ptr), intent(in), value :: c_capm !! The mean anomaly
         type(c_ptr), intent(in), value :: c_rx !! The x-component of the position vector
         type(c_ptr), intent(in), value :: c_ry !! The y-component of the position vector
         type(c_ptr), intent(in), value :: c_rz !! The z-component of the position vector
         type(c_ptr), intent(in), value :: c_vx !! The x-component of the velocity vector
         type(c_ptr), intent(in), value :: c_vy !! The y-component of the velocity vector
         type(c_ptr), intent(in), value :: c_vz !! The z-component of the velocity vector
         ! Internals
         real(DP), dimension(:), pointer :: mu, a, e, inc, capom, omega, capm, rx, ry, rz, vx, vy, vz
         integer(I4B) :: i, nb

         nb = int(nbody, kind=I4B)
         if (nb <= 0) return

         if (c_associated(c_mu)) then
            call c_f_pointer(c_mu, mu, shape=[nb])
         else
            error stop "c_mu is not associated"
         end if

         if (c_associated(c_a)) then
            call c_f_pointer(c_a, a, shape=[nb])
         else
            error stop "c_a is not associated"
         end if

         if (c_associated(c_e)) then
            call c_f_pointer(c_e, e, shape=[nb])
         else
            error stop "c_e is not associated"
         end if

         if (c_associated(c_inc)) then
            call c_f_pointer(c_inc, inc, shape=[nb])
         else
            error stop "c_inc is not associated"
         end if

         if (c_associated(c_capom)) then
            call c_f_pointer(c_capom, capom, shape=[nb])
         else
            error stop "c_capom is not associated"
         end if

         if (c_associated(c_omega)) then
            call c_f_pointer(c_omega, omega, shape=[nb])
         else
            error stop "c_omega is not associated"
         end if

         if (c_associated(c_capm)) then
            call c_f_pointer(c_capm, capm, shape=[nb])
         else
            error stop "c_capm is not associated"
         end if

         if (c_associated(c_rx)) then
            call c_f_pointer(c_rx, rx, shape=[nb])
         else
            error stop "c_rx is not associated"
         end if

         if (c_associated(c_ry)) then
            call c_f_pointer(c_ry, ry, shape=[nb])
         else
            error stop "c_ry is not associated"
         end if

         if (c_associated(c_rz)) then
            call c_f_pointer(c_rz, rz, shape=[nb])
         else
            error stop "c_rz is not associated"
         end if

         if (c_associated(c_vx)) then
            call c_f_pointer(c_vx, vx, shape=[nb])
         else
            error stop "c_vx is not associated"
         end if

         if (c_associated(c_vy)) then
            call c_f_pointer(c_vy, vy, shape=[nb])
         else
            error stop "c_vy is not associated"
         end if

         if (c_associated(c_vz)) then
            call c_f_pointer(c_vz, vz, shape=[nb])
         else
            error stop "c_vz is not associated"
         end if

#ifdef DOCONLOC
         do concurrent (i = 1:nb) shared(mu, a, e, inc, capom, omega, capm, rx, ry, rz, vx, vy, vz)
#else
         do concurrent (i = 1:nb)
#endif
            call swiftest_orbel_el2xv(mu(i), a(i), e(i), inc(i), capom(i), omega(i), capm(i), &
                                      rx(i), ry(i), rz(i), vx(i), vy(i), vz(i))
         end do

         return
      end subroutine bindings_orbel_el2xv

      subroutine bindings_orbel_xv2el(nbody, c_mu, c_rx, c_ry, c_rz, c_vx, c_vy, c_vz, &
                                      c_a, c_e, c_inc, c_capom, c_omega, c_capm, c_varpi, c_lam, c_f, c_cape, c_capf) &
         bind(c, name="bindings_orbel_xv2el")
         !! author: David A. Minton
         !!
         !! Implements a bindings version of swiftest_orbel_xv2el to be called from Python via Cython
         implicit none
         ! Arguments
         integer(c_int), intent(in), value :: nbody !! The number of bodies
         type(c_ptr), intent(in), value :: c_mu !! The gravitational parameter G*(M+m)
         type(c_ptr), intent(in), value :: c_rx !! The x-component of the position vector
         type(c_ptr), intent(in), value :: c_ry !! The y-component of the position vector
         type(c_ptr), intent(in), value :: c_rz !! The z-component of the position vector
         type(c_ptr), intent(in), value :: c_vx !! The x-component of the velocity vector
         type(c_ptr), intent(in), value :: c_vy !! The y-component of the velocity vector
         type(c_ptr), intent(in), value :: c_vz !! The z-component of the velocity vector
         type(c_ptr), intent(in), value :: c_a !! The semi-major axis
         type(c_ptr), intent(in), value :: c_e !! The eccentricity
         type(c_ptr), intent(in), value :: c_inc !! The inclination
         type(c_ptr), intent(in), value :: c_capom !! The longitude of the ascending node
         type(c_ptr), intent(in), value :: c_omega !! The argument of periapsis
         type(c_ptr), intent(in), value :: c_capm !! The mean anomaly
         type(c_ptr), intent(in), value :: c_varpi !! The longitude of periapsis
         type(c_ptr), intent(in), value :: c_lam !! The mean longitude
         type(c_ptr), intent(in), value :: c_f !! The true anomaly
         type(c_ptr), intent(in), value :: c_cape !! The eccentric anomaly (elliptical orbits)
         type(c_ptr), intent(in), value :: c_capf !! The hyperbolic anomaly (hyperbolic orbits; dimensionless, not an angle)
         ! Internals
         real(DP), dimension(:), pointer :: mu, rx, ry, rz, vx, vy, vz, a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf
         integer(I4B) :: i, nb

         nb = int(nbody, kind=I4B)
         if (nb <= 0) return

         if (c_associated(c_mu)) then
            call c_f_pointer(c_mu, mu, shape=[nb])
         else
            error stop "c_mu is not associated"
         end if

         if (c_associated(c_rx)) then
            call c_f_pointer(c_rx, rx, shape=[nb])
         else
            error stop "c_rx is not associated"
         end if

         if (c_associated(c_ry)) then
            call c_f_pointer(c_ry, ry, shape=[nb])
         else
            error stop "c_ry is not associated"
         end if

         if (c_associated(c_rz)) then
            call c_f_pointer(c_rz, rz, shape=[nb])
         else
            error stop "c_rz is not associated"
         end if

         if (c_associated(c_vx)) then
            call c_f_pointer(c_vx, vx, shape=[nb])
         else
            error stop "c_vx is not associated"
         end if

         if (c_associated(c_vy)) then
            call c_f_pointer(c_vy, vy, shape=[nb])
         else
            error stop "c_vy is not associated"
         end if

         if (c_associated(c_vz)) then
            call c_f_pointer(c_vz, vz, shape=[nb])
         else
            error stop "c_vz is not associated"
         end if

         if (c_associated(c_a)) then
            call c_f_pointer(c_a, a, shape=[nb])
         else
            error stop "c_a is not associated"
         end if

         if (c_associated(c_e)) then
            call c_f_pointer(c_e, e, shape=[nb])
         else
            error stop "c_e is not associated"
         end if

         if (c_associated(c_inc)) then
            call c_f_pointer(c_inc, inc, shape=[nb])
         else
            error stop "c_inc is not associated"
         end if

         if (c_associated(c_capom)) then
            call c_f_pointer(c_capom, capom, shape=[nb])
         else
            error stop "c_capom is not associated"
         end if

         if (c_associated(c_omega)) then
            call c_f_pointer(c_omega, omega, shape=[nb])
         else
            error stop "c_omega is not associated"
         end if

         if (c_associated(c_capm)) then
            call c_f_pointer(c_capm, capm, shape=[nb])
         else
            error stop "c_capm is not associated"
         end if

         if (c_associated(c_varpi)) then
            call c_f_pointer(c_varpi, varpi, shape=[nb])
         else
            error stop "c_varpi is not associated"
         end if

         if (c_associated(c_lam)) then
            call c_f_pointer(c_lam, lam, shape=[nb])
         else
            error stop "c_lam is not associated"
         end if

         if (c_associated(c_f)) then
            call c_f_pointer(c_f, f, shape=[nb])
         else
            error stop "c_f is not associated"
         end if

         if (c_associated(c_cape)) then
            call c_f_pointer(c_cape, cape, shape=[nb])
         else
            error stop "c_cape is not associated"
         end if

         if (c_associated(c_capf)) then
            call c_f_pointer(c_capf, capf, shape=[nb])
         else
            error stop "c_capf is not associated"
         end if

#ifdef DOCONLOC
         do concurrent (i = 1:nb) shared(mu, rx, ry, rz, vx, vy, vz, a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
#else
         do concurrent (i = 1:nb)
#endif
            call swiftest_orbel_xv2el(mu(i), rx(i), ry(i), rz(i), vx(i), vy(i), vz(i), &
                                      a(i), e(i), inc(i), capom(i), omega(i), capm(i), varpi(i), lam(i), f(i), cape(i), capf(i))
         end do


         return
      end subroutine bindings_orbel_xv2el

      subroutine bindings_coord_h2b(nbody, GMcb, c_Gmass, c_rhx, c_rhy, c_rhz, c_vhx, c_vhy, c_vhz, &
                                    c_rbcb, c_vbcb, c_rbx, c_rby, c_rbz, c_vbx, c_vby, c_vbz) &
         bind(c, name="bindings_coord_h2b")
         !! author: David A. Minton
         !!
         !! Implements a C-callable bindings version of heliocentric-to-barycentric coordinate conversion.
         use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
         implicit none
         ! Arguments
         integer(c_int), intent(in), value :: nbody !! Number of bodies
         real(c_double), intent(in), value :: GMcb  !! Central body G*mass (0.0 if central body is already in Gmass/rh/vh)
         type(c_ptr), intent(in), value :: c_Gmass  !! Gravitational parameters G*m of bodies (0 for test particles)
         type(c_ptr), intent(in), value :: c_rhx !! Heliocentric position x-component
         type(c_ptr), intent(in), value :: c_rhy !! Heliocentric position y-component
         type(c_ptr), intent(in), value :: c_rhz !! Heliocentric position z-component
         type(c_ptr), intent(in), value :: c_vhx !! Heliocentric velocity x-component
         type(c_ptr), intent(in), value :: c_vhy !! Heliocentric velocity y-component
         type(c_ptr), intent(in), value :: c_vhz !! Heliocentric velocity z-component
         type(c_ptr), intent(in), value :: c_rbcb !! Output barycentric position of central body (3,)
         type(c_ptr), intent(in), value :: c_vbcb !! Output barycentric velocity of central body (3,)
         type(c_ptr), intent(in), value :: c_rbx !! Output barycentric position x-component
         type(c_ptr), intent(in), value :: c_rby !! Output barycentric position y-component
         type(c_ptr), intent(in), value :: c_rbz !! Output barycentric position z-component
         type(c_ptr), intent(in), value :: c_vbx !! Output barycentric velocity x-component
         type(c_ptr), intent(in), value :: c_vby !! Output barycentric velocity y-component
         type(c_ptr), intent(in), value :: c_vbz !! Output barycentric velocity z-component
         ! Internals
         real(DP), dimension(:), pointer :: Gmass, rhx, rhy, rhz, vhx, vhy, vhz, rbx, rby, rbz, vbx, vby, vbz
         real(DP), dimension(:), pointer :: rbcb, vbcb
         real(DP) :: Gmtot, xtmp(NDIM), vtmp(NDIM)
         integer(I4B) :: i, nb

         if (c_associated(c_rbcb)) then
            call c_f_pointer(c_rbcb, rbcb, shape=[NDIM])
         else
            error stop "c_rbcb is not associated"
         end if
         if (c_associated(c_vbcb)) then
            call c_f_pointer(c_vbcb, vbcb, shape=[NDIM])
         else
            error stop "c_vbcb is not associated"
         end if

         nb = int(nbody, kind=I4B)
         if (nb <= 0) then
            rbcb(:) = 0.0_DP
            vbcb(:) = 0.0_DP
            return
         end if

         if (.not. c_associated(c_Gmass)) error stop "c_Gmass is not associated"
         if (.not. c_associated(c_rhx))   error stop "c_rhx is not associated"
         if (.not. c_associated(c_rhy))   error stop "c_rhy is not associated"
         if (.not. c_associated(c_rhz))   error stop "c_rhz is not associated"
         if (.not. c_associated(c_vhx))   error stop "c_vhx is not associated"
         if (.not. c_associated(c_vhy))   error stop "c_vhy is not associated"
         if (.not. c_associated(c_vhz))   error stop "c_vhz is not associated"
         if (.not. c_associated(c_rbx))   error stop "c_rbx is not associated"
         if (.not. c_associated(c_rby))   error stop "c_rby is not associated"
         if (.not. c_associated(c_rbz))   error stop "c_rbz is not associated"
         if (.not. c_associated(c_vbx))   error stop "c_vbx is not associated"
         if (.not. c_associated(c_vby))   error stop "c_vby is not associated"
         if (.not. c_associated(c_vbz))   error stop "c_vbz is not associated"

         call c_f_pointer(c_Gmass, Gmass, shape=[nb])
         call c_f_pointer(c_rhx, rhx, shape=[nb])
         call c_f_pointer(c_rhy, rhy, shape=[nb])
         call c_f_pointer(c_rhz, rhz, shape=[nb])
         call c_f_pointer(c_vhx, vhx, shape=[nb])
         call c_f_pointer(c_vhy, vhy, shape=[nb])
         call c_f_pointer(c_vhz, vhz, shape=[nb])
         call c_f_pointer(c_rbx, rbx, shape=[nb])
         call c_f_pointer(c_rby, rby, shape=[nb])
         call c_f_pointer(c_rbz, rbz, shape=[nb])
         call c_f_pointer(c_vbx, vbx, shape=[nb])
         call c_f_pointer(c_vby, vby, shape=[nb])
         call c_f_pointer(c_vbz, vbz, shape=[nb])

         Gmtot = real(GMcb, kind=DP)
         xtmp(:) = 0.0_DP
         vtmp(:) = 0.0_DP
         do i = 1, nb
            if (ieee_is_finite(Gmass(i)) .and. Gmass(i) > 0.0_DP) then
               if (ieee_is_finite(rhx(i)) .and. ieee_is_finite(rhy(i)) .and. ieee_is_finite(rhz(i)) .and. &
                   ieee_is_finite(vhx(i)) .and. ieee_is_finite(vhy(i)) .and. ieee_is_finite(vhz(i))) then
                  Gmtot = Gmtot + Gmass(i)
                  xtmp(1) = xtmp(1) + Gmass(i) * rhx(i)
                  xtmp(2) = xtmp(2) + Gmass(i) * rhy(i)
                  xtmp(3) = xtmp(3) + Gmass(i) * rhz(i)
                  vtmp(1) = vtmp(1) + Gmass(i) * vhx(i)
                  vtmp(2) = vtmp(2) + Gmass(i) * vhy(i)
                  vtmp(3) = vtmp(3) + Gmass(i) * vhz(i)
               end if
            end if
         end do

         if (Gmtot > 0.0_DP) then
            rbcb(:) = -xtmp(:) / Gmtot
            vbcb(:) = -vtmp(:) / Gmtot
         else
            rbcb(:) = 0.0_DP
            vbcb(:) = 0.0_DP
         end if

#ifdef DOCONLOC
         do concurrent (i = 1:nb) shared(rhx, rhy, rhz, vhx, vhy, vhz, rbx, rby, rbz, vbx, vby, vbz, rbcb, vbcb)
#else
         do concurrent (i = 1:nb)
#endif
            rbx(i) = rhx(i) + rbcb(1)
            rby(i) = rhy(i) + rbcb(2)
            rbz(i) = rhz(i) + rbcb(3)
            vbx(i) = vhx(i) + vbcb(1)
            vby(i) = vhy(i) + vbcb(2)
            vbz(i) = vhz(i) + vbcb(3)
         end do

         return
      end subroutine bindings_coord_h2b


      subroutine bindings_coord_b2h(nbody, c_rbcb, c_vbcb, c_rbx, c_rby, c_rbz, c_vbx, c_vby, c_vbz, &
                                    c_rhx, c_rhy, c_rhz, c_vhx, c_vhy, c_vhz) &
         bind(c, name="bindings_coord_b2h")
         !! author: David A. Minton
         !!
         !! Implements a C-callable bindings version of barycentric-to-heliocentric coordinate conversion.
         implicit none
         ! Arguments
         integer(c_int), intent(in), value :: nbody !! Number of bodies
         type(c_ptr), intent(in), value :: c_rbcb !! Barycentric position of central body (3,)
         type(c_ptr), intent(in), value :: c_vbcb !! Barycentric velocity of central body (3,)
         type(c_ptr), intent(in), value :: c_rbx !! Barycentric position x-component
         type(c_ptr), intent(in), value :: c_rby !! Barycentric position y-component
         type(c_ptr), intent(in), value :: c_rbz !! Barycentric position z-component
         type(c_ptr), intent(in), value :: c_vbx !! Barycentric velocity x-component
         type(c_ptr), intent(in), value :: c_vby !! Barycentric velocity y-component
         type(c_ptr), intent(in), value :: c_vbz !! Barycentric velocity z-component
         type(c_ptr), intent(in), value :: c_rhx !! Output heliocentric position x-component
         type(c_ptr), intent(in), value :: c_rhy !! Output heliocentric position y-component
         type(c_ptr), intent(in), value :: c_rhz !! Output heliocentric position z-component
         type(c_ptr), intent(in), value :: c_vhx !! Output heliocentric velocity x-component
         type(c_ptr), intent(in), value :: c_vhy !! Output heliocentric velocity y-component
         type(c_ptr), intent(in), value :: c_vhz !! Output heliocentric velocity z-component
         ! Internals
         real(DP), dimension(:), pointer :: rbx, rby, rbz, vbx, vby, vbz, rhx, rhy, rhz, vhx, vhy, vhz
         real(DP), dimension(:), pointer :: rbcb, vbcb
         integer(I4B) :: i, nb

         nb = int(nbody, kind=I4B)
         if (nb <= 0) return

         if (.not. c_associated(c_rbcb)) error stop "c_rbcb is not associated"
         if (.not. c_associated(c_vbcb)) error stop "c_vbcb is not associated"
         if (.not. c_associated(c_rbx))  error stop "c_rbx is not associated"
         if (.not. c_associated(c_rby))  error stop "c_rby is not associated"
         if (.not. c_associated(c_rbz))  error stop "c_rbz is not associated"
         if (.not. c_associated(c_vbx))  error stop "c_vbx is not associated"
         if (.not. c_associated(c_vby))  error stop "c_vby is not associated"
         if (.not. c_associated(c_vbz))  error stop "c_vbz is not associated"
         if (.not. c_associated(c_rhx))  error stop "c_rhx is not associated"
         if (.not. c_associated(c_rhy))  error stop "c_rhy is not associated"
         if (.not. c_associated(c_rhz))  error stop "c_rhz is not associated"
         if (.not. c_associated(c_vhx))  error stop "c_vhx is not associated"
         if (.not. c_associated(c_vhy))  error stop "c_vhy is not associated"
         if (.not. c_associated(c_vhz))  error stop "c_vhz is not associated"

         call c_f_pointer(c_rbcb, rbcb, shape=[NDIM])
         call c_f_pointer(c_vbcb, vbcb, shape=[NDIM])
         call c_f_pointer(c_rbx, rbx, shape=[nb])
         call c_f_pointer(c_rby, rby, shape=[nb])
         call c_f_pointer(c_rbz, rbz, shape=[nb])
         call c_f_pointer(c_vbx, vbx, shape=[nb])
         call c_f_pointer(c_vby, vby, shape=[nb])
         call c_f_pointer(c_vbz, vbz, shape=[nb])
         call c_f_pointer(c_rhx, rhx, shape=[nb])
         call c_f_pointer(c_rhy, rhy, shape=[nb])
         call c_f_pointer(c_rhz, rhz, shape=[nb])
         call c_f_pointer(c_vhx, vhx, shape=[nb])
         call c_f_pointer(c_vhy, vhy, shape=[nb])
         call c_f_pointer(c_vhz, vhz, shape=[nb])

#ifdef DOCONLOC
         do concurrent (i = 1:nb) shared(rbx, rby, rbz, vbx, vby, vbz, rhx, rhy, rhz, vhx, vhy, vhz, rbcb, vbcb)
#else
         do concurrent (i = 1:nb)
#endif
            rhx(i) = rbx(i) - rbcb(1)
            rhy(i) = rby(i) - rbcb(2)
            rhz(i) = rbz(i) - rbcb(3)
            vhx(i) = vbx(i) - vbcb(1)
            vhy(i) = vby(i) - vbcb(2)
            vhz(i) = vbz(i) - vbcb(3)
         end do

         return
      end subroutine bindings_coord_b2h


      subroutine bindings_drift_kepler(nbody, c_mu, c_rx, c_ry, c_rz, c_vx, c_vy, c_vz, dt, c_iflag) &
         bind(c, name="bindings_drift_kepler")
         !! author: David A. Minton
         !!
         !! C-callable two-body (Keplerian) drift of nbody independent orbits by dt, in place, with Swiftest's Kepler
         !! solver. iflag is nonzero where the solver failed; those bodies are returned unchanged.
         implicit none
         ! Arguments
         integer(c_int), intent(in), value :: nbody  !! Number of bodies
         type(c_ptr), intent(in), value :: c_mu      !! G*(central mass + body mass) of each orbit
         type(c_ptr), intent(in), value :: c_rx !! Position x-component (updated in place)
         type(c_ptr), intent(in), value :: c_ry !! Position y-component (updated in place)
         type(c_ptr), intent(in), value :: c_rz !! Position z-component (updated in place)
         type(c_ptr), intent(in), value :: c_vx !! Velocity x-component (updated in place)
         type(c_ptr), intent(in), value :: c_vy !! Velocity y-component (updated in place)
         type(c_ptr), intent(in), value :: c_vz !! Velocity z-component (updated in place)
         real(c_double), intent(in), value :: dt     !! Time to drift (may be negative)
         type(c_ptr), intent(in), value :: c_iflag   !! Output error flag of each orbit
         ! Internals
         real(DP), dimension(:), pointer :: mu, rx, ry, rz, vx, vy, vz
         integer(c_int), dimension(:), pointer :: iflag
         real(DP), dimension(:), allocatable :: dtv
         real(DP), dimension(:,:), allocatable :: state
         integer(I4B), dimension(:), allocatable :: iflagv
         integer(I4B) :: nb

         nb = int(nbody, kind=I4B)
         if (nb <= 0) return
         if (.not. (c_associated(c_mu) .and. c_associated(c_rx) .and. c_associated(c_ry) .and. c_associated(c_rz) .and. &
                    c_associated(c_vx) .and. c_associated(c_vy) .and. c_associated(c_vz) .and. c_associated(c_iflag))) &
            error stop "bindings_drift_kepler: an array argument is not associated"
         call c_f_pointer(c_mu, mu, shape=[nb])
         call c_f_pointer(c_rx, rx, shape=[nb])
         call c_f_pointer(c_ry, ry, shape=[nb])
         call c_f_pointer(c_rz, rz, shape=[nb])
         call c_f_pointer(c_vx, vx, shape=[nb])
         call c_f_pointer(c_vy, vy, shape=[nb])
         call c_f_pointer(c_vz, vz, shape=[nb])
         call c_f_pointer(c_iflag, iflag, shape=[nb])

         allocate(dtv(nb), iflagv(nb), state(nb, 6))
         dtv(:) = real(dt, kind=DP)
         state(:, 1) = rx; state(:, 2) = ry; state(:, 3) = rz; state(:, 4) = vx; state(:, 5) = vy; state(:, 6) = vz
         call swiftest_drift_kepler_vec(nb, mu, rx, ry, rz, vx, vy, vz, dtv, iflagv)
         iflag(:) = int(iflagv(:), kind=c_int)
         where(iflagv(:) /= 0) ! A failed solve may leave a partial update: return the body unchanged
            rx = state(:, 1); ry = state(:, 2); rz = state(:, 3); vx = state(:, 4); vy = state(:, 5); vz = state(:, 6)
         end where

         return
      end subroutine bindings_drift_kepler

      function bindings_laplace_coefficient(alpha, s, j, n) result(ans) bind(c, name="bindings_laplace_coefficient")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `compute_laplace_coefficient`: returns the Laplace coefficient $b_s^{(j)}(\alpha)$ or its
         !! `n`th derivative with respect to $\alpha$.
         implicit none
         real(c_double), value, intent(in) :: alpha !! Ratio of the inner to outer semimajor axis
         real(c_double), value, intent(in) :: s     !! Order $s$ of the Laplace coefficient
         integer(c_int), value, intent(in) :: j     !! Index $j$ of the Laplace coefficient
         integer(c_int), value, intent(in) :: n     !! Order of the derivative (0 gives the coefficient itself)
         real(c_double)                    :: ans   !! Laplace coefficient or its `n`th derivative

         real(DP) :: falpha, fs, fans
         integer(I4B) :: fj, fn

         falpha = real(alpha, kind=DP)
         fs = real(s, kind=DP)
         fj = int(j, kind=I4B)
         fn = int(n, kind=I4B)

         fans = compute_laplace_coefficient(falpha, fj, fs, fn)
         ans = real(fans, kind=c_double)

         return
   end function bindings_laplace_coefficient

      subroutine bindings_radiation_occulted_fraction(n, alpha_occ, alpha_src, theta, frac) &
            bind(c, name="bindings_radiation_occulted_fraction")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `swiftest_radiation_occulted_fraction`, element by element over n values
         implicit none
         integer(c_int), value,        intent(in)  :: n         !! Number of values
         real(c_double), dimension(n), intent(in)  :: alpha_occ !! Angular radius of the occulter (radians)
         real(c_double), dimension(n), intent(in)  :: alpha_src !! Angular radius of the source (radians)
         real(c_double), dimension(n), intent(in)  :: theta     !! Separation of their centres (radians)
         real(c_double), dimension(n), intent(out) :: frac      !! Fraction of the source hidden

         frac(:) = swiftest_radiation_occulted_fraction(real(alpha_occ, DP), real(alpha_src, DP), real(theta, DP))

         return
      end subroutine bindings_radiation_occulted_fraction

      subroutine bindings_radiation_shadow_coefficient(n, rho, sin_beta, sin_alpha_src, c1) &
            bind(c, name="bindings_radiation_shadow_coefficient")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `swiftest_radiation_shadow_coefficient`, element by element over n values
         implicit none
         integer(c_int), value,        intent(in)  :: n             !! Number of values
         real(c_double), dimension(n), intent(in)  :: rho           !! Occulter radius over orbital radius
         real(c_double), dimension(n), intent(in)  :: sin_beta      !! Sine of the source's declination
         real(c_double), dimension(n), intent(in)  :: sin_alpha_src !! Sine of the source's angular radius
         real(c_double), dimension(n), intent(out) :: c1            !! First Fourier coefficient of the shadow

         c1(:) = swiftest_radiation_shadow_coefficient(real(rho, DP), real(sin_beta, DP), real(sin_alpha_src, DP))

         return
      end subroutine bindings_radiation_shadow_coefficient

      subroutine bindings_radiation_eclipse_factor(n, rho, sin_beta, sin_alpha_src, f) &
            bind(c, name="bindings_radiation_eclipse_factor")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `swiftest_radiation_eclipse_factor`, element by element over n values
         implicit none
         integer(c_int), value,        intent(in)  :: n             !! Number of values
         real(c_double), dimension(n), intent(in)  :: rho           !! Occulter radius over orbital radius
         real(c_double), dimension(n), intent(in)  :: sin_beta      !! Sine of the source's declination
         real(c_double), dimension(n), intent(in)  :: sin_alpha_src !! Sine of the source's angular radius
         real(c_double), dimension(n), intent(out) :: f             !! Geometric factor of the eclipse torque

         f(:) = swiftest_radiation_eclipse_factor(real(rho, DP), real(sin_beta, DP), real(sin_alpha_src, DP))

         return
      end subroutine bindings_radiation_eclipse_factor

      subroutine bindings_radiation_shadow_orbit_average(n, rho, sin_eps, avg) &
            bind(c, name="bindings_radiation_shadow_orbit_average")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `swiftest_radiation_shadow_orbit_average`, element by element over n values
         implicit none
         integer(c_int), value,        intent(in)  :: n       !! Number of values
         real(c_double), dimension(n), intent(in)  :: rho     !! Occulter radius over orbital radius
         real(c_double), dimension(n), intent(in)  :: sin_eps !! Sine of the occulter's obliquity
         real(c_double), dimension(n), intent(out) :: avg     !! Orbit average of sin(delta/2)

         avg(:) = swiftest_radiation_shadow_orbit_average(real(rho, DP), real(sin_eps, DP))

         return
      end subroutine bindings_radiation_shadow_orbit_average

      subroutine bindings_radiation_seasonal_lag(n, luminosity, sigma, emissivity, gamma, albedo, period, distance, zeta) &
            bind(c, name="bindings_radiation_seasonal_lag")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `swiftest_radiation_seasonal_lag`, element by element over n periods and distances, for a
         !! source of the given luminosity. All quantities are in the same (simulation) units, sigma being the
         !! Stefan-Boltzmann constant in them.
         implicit none
         integer(c_int), value,        intent(in)  :: n          !! Number of values
         real(c_double), value,        intent(in)  :: luminosity !! Luminosity of the source
         real(c_double), value,        intent(in)  :: sigma      !! Stefan-Boltzmann constant
         real(c_double), value,        intent(in)  :: emissivity !! Emissivity of the body
         real(c_double), value,        intent(in)  :: gamma      !! Thermal inertia of the body
         real(c_double), value,        intent(in)  :: albedo     !! Bond albedo of the body
         real(c_double), dimension(n), intent(in)  :: period     !! Period of the heating cycle
         real(c_double), dimension(n), intent(in)  :: distance   !! Distance from the source
         real(c_double), dimension(n), intent(out) :: zeta       !! Lag angle (radians)
         ! Internals
         real(DP) :: lag_c

         lag_c = 0.5_DP * (real(sigma, DP) / PI**5)**0.25_DP * real(luminosity, DP)**0.75_DP
         zeta(:) = swiftest_radiation_seasonal_lag(lag_c, real(emissivity, DP), real(gamma, DP), real(albedo, DP), &
                                                   real(period, DP), real(distance, DP))

         return
      end subroutine bindings_radiation_seasonal_lag

      subroutine bindings_ext_pert_tidal(n, GM, rpert, rbody, acc) bind(c, name="bindings_ext_pert_tidal")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `swiftest_ext_pert_tidal`: the acceleration of each of n bodies relative to a central
         !! body, caused by a perturber. Array arguments are in Fortran (column-major) order: rbody and acc are (3,n).
         implicit none
         integer(c_int), value,             intent(in)  :: n     !! Number of bodies
         real(c_double), value,             intent(in)  :: GM    !! G*mass of the perturber
         real(c_double), dimension(3),      intent(in)  :: rpert !! Position of the perturber relative to the central body
         real(c_double), dimension(3, n),   intent(in)  :: rbody !! Positions of the bodies relative to the central body
         real(c_double), dimension(3, n),   intent(out) :: acc   !! Accelerations of the bodies caused by the perturber
         ! Internals
         integer(I4B) :: i

         do i = 1, n
            acc(:, i) = swiftest_ext_pert_tidal(real(GM, DP), real(rpert, DP), real(rbody(:, i), DP))
         end do

         return
      end subroutine bindings_ext_pert_tidal

      subroutine bindings_collision_regime(mass, radius, Ip, rb, vb, Lrot, Mcb, min_mfrag, max_rot, regime, mass_dist, &
                                           Qloss, lbelow_min, hr_orbit) bind(c, name="bindings_collision_regime")
         !! author: David A. Minton
         !!
         !! Determines the collisional regime of a pair of impactors using collision_regime_SI. All dimensional quantities are
         !! in SI units. Array arguments are in Fortran (column-major) order: Ip, rb and vb are (3,2).
         implicit none
         real(c_double), dimension(2),   intent(in)  :: mass !! Masses of the two impactors (kg)
         real(c_double), dimension(2),   intent(in)  :: radius !! Radii of the two impactors (m)
         real(c_double), dimension(3, 2), intent(in)  :: Ip !! Principal moments of inertia of the two impactors (units of $mR^2$)
         real(c_double), dimension(3, 2), intent(in)  :: rb !! Barycentric positions of the two impactors (m)
         real(c_double), dimension(3, 2), intent(in)  :: vb !! Barycentric velocities of the two impactors (m/s)
         real(c_double), dimension(3, 2), intent(in)  :: Lrot !! Spin angular momenta of the two impactors (kg m^2 rad/s)
         real(c_double), value,          intent(in)  :: Mcb !! Mass of the central body (kg)
         real(c_double), value,          intent(in)  :: min_mfrag !! Minimum fragment mass (kg)
         real(c_double), value,          intent(in)  :: max_rot !! Maximum rotation rate of a merged body (deg/s)
         integer(c_int),                 intent(out) :: regime !! The collisional regime
         real(c_double), dimension(3),   intent(out) :: mass_dist !! Largest remnant, second-largest remnant, and remainder (kg)
         real(c_double),                 intent(out) :: Qloss !! Energy lost in the collision (J)
         integer(c_int),                 intent(out) :: lbelow_min !! 1 if an impactor is below the minimum fragment mass, else 0
         real(c_double), dimension(3),   intent(out) :: hr_orbit !! Predicted hit-and-run orbit (see `collision_regime_SI`)
         ! Internals
         integer(I4B) :: fregime
         real(DP), dimension(NMASS_DIST) :: fmass_dist
         real(DP) :: fQloss
         logical :: flbelow_min
         real(DP), dimension(3) :: fhr_orbit

         call collision_regime_SI(real(mass, DP), real(radius, DP), real(Ip, DP), real(rb, DP), real(vb, DP), real(Lrot, DP), &
                                  real(Mcb, DP), real(min_mfrag, DP), real(max_rot, DP), fregime, fmass_dist, fQloss, &
                                  flbelow_min, fhr_orbit)
         regime = int(fregime, kind=c_int)
         hr_orbit(:) = real(fhr_orbit(:), kind=c_double)
         mass_dist(:) = real(fmass_dist(:), kind=c_double)
         Qloss = real(fQloss, kind=c_double)
         lbelow_min = merge(1_c_int, 0_c_int, flbelow_min)

         return
      end subroutine bindings_collision_regime

      subroutine bindings_accel_total(c_integrator, c_param_file_name, nmax, id, acc, acb, n) &
         bind(c, name="bindings_accel_total")
         !! author: David A. Minton
         !!
         !! Sets up the run in a parameter file as the driver does, and returns the total acceleration of every body at the
         !! initial time from swiftest_kick_accel_total_system: the massive bodies' then the test particles', relative to
         !! the central body, with their ids, and the central body's acceleration relative to the barycenter. Velocities
         !! are taken as true velocities. Array arguments are in Fortran (column-major) order: acc is (3,nmax).
         implicit none
         character(kind=c_char), dimension(*), intent(in)  :: c_integrator      !! Integrator name
         character(kind=c_char), dimension(*), intent(in)  :: c_param_file_name !! Parameter file
         integer(c_int), value,                intent(in)  :: nmax              !! Size of id and acc
         integer(c_int),  dimension(nmax),     intent(out) :: id                !! Id of each body
         real(c_double),  dimension(3, nmax),  intent(out) :: acc               !! Acceleration of each body
         real(c_double),  dimension(3),        intent(out) :: acb               !! Acceleration of the central body
         integer(c_int),                       intent(out) :: n                 !! Number of bodies returned (-1: nmax too small)
         ! Internals
         character(len=:), allocatable :: integrator, param_file_name, display_style
         class(swiftest_nbody_system), allocatable, target :: nbody_system
         class(swiftest_storage), allocatable :: system_history
         type(swiftest_parameters) :: param
         type(swiftest_ext_pert_child) :: child
         real(DP), dimension(NDIM) :: acb_f, vtmp
         integer(I4B) :: npl, ntp, i

         call bindings_c2f_string(c_integrator, integrator)
         call bindings_c2f_string(c_param_file_name, param_file_name)
         display_style = "QUIET"
         call swiftest_io_get_args(integrator, param_file_name, display_style, from_cli=.false.)
         call param%set_integrator(integrator)
         param%display_style = trim(adjustl(display_style))
         call param%read_in(param_file_name)
         param%iloop = 0
         call swiftest_util_setup_construct_system(nbody_system, param)
         if (param%lyorp) call swiftest_spin_read_yorp(param)
         call nbody_system%initialize(system_history, param)
         call nbody_system%initialize_addons(system_history, param)
         nbody_system%t = param%t0
         if (param%lext_pert) call swiftest_ext_pert_setup(child, nbody_system, param)
         call swiftest_facet_radiation_resolve(nbody_system, param)
         call swiftest_figure_start(nbody_system, param)

         associate(sys => nbody_system, cb => nbody_system%cb, pl => nbody_system%pl, tp => nbody_system%tp)
            npl = pl%nbody
            ntp = tp%nbody
            if (npl > 0) pl%lmask(1:npl) = pl%status(1:npl) /= INACTIVE
            if (ntp > 0) tp%lmask(1:ntp) = tp%status(1:ntp) /= INACTIVE
            ! The splitting integrators carry pseudovelocities with general relativity; this needs the true velocities
            if (param%lgr_pseudovel) then
               do i = 1, npl
                  vtmp(:) = pl%vh(:, i)
                  call swiftest_gr_pseudovel2vel(param, pl%mu(i), pl%rh(:, i), vtmp(:), pl%vh(:, i))
               end do
               do i = 1, ntp
                  vtmp(:) = tp%vh(:, i)
                  call swiftest_gr_pseudovel2vel(param, tp%mu(i), tp%rh(:, i), vtmp(:), tp%vh(:, i))
               end do
            end if
            ! The rotation phase read in is that at the initial time
            cb%rotphase_t = sys%t
            cb%rotphase_end_t = sys%t
            call sys%accel_total(param, sys%t, acb_f)
            if (npl + ntp > nmax) then
               n = -1
            else
               n = npl + ntp
               if (npl > 0) then
                  id(1:npl) = int(pl%id(1:npl), kind=c_int)
                  acc(:, 1:npl) = real(pl%ah(:, 1:npl), kind=c_double)
               end if
               if (ntp > 0) then
                  id(npl + 1:npl + ntp) = int(tp%id(1:ntp), kind=c_int)
                  acc(:, npl + 1:npl + ntp) = real(tp%ah(:, 1:ntp), kind=c_double)
               end if
               acb(:) = real(acb_f(:), kind=c_double)
            end if
         end associate
         if (param%lext_pert) call swiftest_ext_pert_finish(child)
         ! Close the log, as the driver does at the end of a run. The next call opens it again with STATUS="REPLACE",
         ! which is an error for a unit still connected to it (LLVM Flang takes it to be the same file even in another
         ! directory).
         if (param%log_output) close(param%display_unit)

         return
      end subroutine bindings_accel_total

      function bindings_arrow_io_selftest(c_dirpath, mode) result(rc) bind(c, name="bindings_arrow_io_selftest")
         !! author: David A. Minton
         !!
         !! Exercises Fortran arrow_io stream creation, zero-copy scalar/vector/UTF8 batch writing,
         !! incremental append, batch truncation, O(1) random-access batch seeking, Python->Fortran
         !! IPC readback, and float32 precision conversion.
         implicit none
         character(kind=c_char), dimension(*), intent(in) :: c_dirpath !! Null-terminated path of the test directory
         integer(c_int), value, intent(in) :: mode !! Test stage to run (1 to 4)
         integer(c_int) :: rc !! Return code: 0 on success, otherwise a code identifying the failed check

         character(len=:), allocatable :: dirpath, ds_dir, frames_file, pl_file, tp_file, py_file, f32_file
         type(arrow_schema) :: sch_frames, sch_pl, sch_tp, sch_f32
         type(arrow_writer) :: wr_frames, wr_pl, wr_tp, wr_f32
         type(arrow_reader) :: rd
         integer(I8B) :: nbatches, nrows
         integer(I4B) :: ncols, col_type, list_size, ierr
         real(DP), dimension(:), allocatable :: gmass_arr
         integer(I4B), dimension(:), allocatable :: id_arr
         real(DP), dimension(:,:), allocatable :: rh_arr, vh_arr
         character(len=NAMELEN), dimension(:), allocatable :: name_arr
         real(DP), parameter :: TOL_DP = 1.0e-14_DP, TOL_SP = 1.0e-6_DP

         rc = 0_c_int
         ierr = 0_I4B
         call bindings_c2f_string(c_dirpath, dirpath)
         ds_dir = dirpath // "/data.swiftest"
         frames_file = ds_dir // "/frames.arrows"
         pl_file = ds_dir // "/pl_states.arrows"
         tp_file = ds_dir // "/tp_states.arrows"
         py_file = dirpath // "/py_init_cond.arrows"
         f32_file = ds_dir // "/float32_states.arrows"

         if (mode == 1_c_int) then
            call arrow_io_mkdir_p(ds_dir, "selftest mkdir", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 101_c_int; return; end if

            ! 1. Write frames.arrows Batch 1 (2 frames: npl=[2, 3], pl_offset=[0, 2])
            call sch_frames%init(4_I4B, "selftest sch_frames", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 102_c_int; return; end if
            call sch_frames%set_col(1_I4B, "frame_id",  ARROW_INT64, iostat=ierr)
            call sch_frames%set_col(2_I4B, "time",      ARROW_FLOAT64, iostat=ierr)
            call sch_frames%set_col(3_I4B, "npl",       ARROW_INT32, iostat=ierr)
            call sch_frames%set_col(4_I4B, "pl_offset", ARROW_INT64, iostat=ierr)

            call wr_frames%open(frames_file, sch_frames, lappend=.false., call_identifier="selftest wr_frames", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 103_c_int; return; end if
            call wr_frames%begin_batch(2_I8B, iostat=ierr)
            call wr_frames%set_col(1_I4B, [0_I8B, 1_I8B], iostat=ierr)
            call wr_frames%set_col(2_I4B, [0.0_DP, 0.5_DP], iostat=ierr)
            call wr_frames%set_col(3_I4B, [2_I4B, 3_I4B], iostat=ierr)
            call wr_frames%set_col(4_I4B, [0_I8B, 2_I8B], iostat=ierr)
            call wr_frames%write_batch("selftest wr_frames batch1", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 104_c_int; return; end if
            call wr_frames%close(iostat=ierr)
            call sch_frames%destroy()

            ! 2. Write pl_states.arrows Batch 1 (5 active observations across the 2 frames)
            call sch_pl%init(5_I4B, "selftest sch_pl", iostat=ierr)
            call sch_pl%set_col(1_I4B, "id",    ARROW_INT32, iostat=ierr)
            call sch_pl%set_col(2_I4B, "name",  ARROW_UTF8, iostat=ierr)
            call sch_pl%set_col(3_I4B, "Gmass", ARROW_FLOAT64, iostat=ierr)
            call sch_pl%set_col(4_I4B, "rh",    ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)
            call sch_pl%set_col(5_I4B, "vh",    ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)

            allocate(id_arr(5), name_arr(5), gmass_arr(5), rh_arr(3, 5), vh_arr(3, 5))
            id_arr = [1_I4B, 2_I4B, 1_I4B, 3_I4B, 4_I4B]
            name_arr(1) = "Target"
            name_arr(2) = "Projectile"
            name_arr(3) = "Target"
            name_arr(4) = "Newbody0000003"
            name_arr(5) = "Newbody0000004"
            gmass_arr = [1.0e-7_DP, 1.0e-8_DP, 9.5e-8_DP, 8.0e-9_DP, 7.0e-9_DP]
            rh_arr = reshape([1.0_DP, 0.0_DP, 0.0_DP, &
                              1.0_DP, 1.0e-4_DP, 0.0_DP, &
                              0.0_DP, 1.0_DP, 0.0_DP, &
                              0.0_DP, 1.001_DP, 1.0e-3_DP, &
                              0.0_DP, 0.999_DP, -1.0e-3_DP], [3, 5])
            vh_arr = reshape([0.0_DP, 6.28_DP, 0.0_DP, &
                              0.05_DP, 4.28_DP, 0.0_DP, &
                              -6.28_DP, 0.0_DP, 0.0_DP, &
                              -6.20_DP, 0.10_DP, 0.02_DP, &
                              -6.35_DP, -0.10_DP, -0.02_DP], [3, 5])

            call wr_pl%open(pl_file, sch_pl, lappend=.false., call_identifier="selftest wr_pl", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 105_c_int; return; end if
            call wr_pl%begin_batch(5_I8B, iostat=ierr)
            call wr_pl%set_col(1_I4B, id_arr, iostat=ierr)
            call wr_pl%set_col(2_I4B, name_arr, iostat=ierr)
            call wr_pl%set_col(3_I4B, gmass_arr, iostat=ierr)
            call wr_pl%set_col(4_I4B, rh_arr, iostat=ierr)
            call wr_pl%set_col(5_I4B, vh_arr, iostat=ierr)
            call wr_pl%write_batch("selftest wr_pl batch1", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 106_c_int; return; end if
            call wr_pl%close(iostat=ierr)
            call sch_pl%destroy()

            ! 3. Write empty (0-row) tp_states.arrows batch to verify zero-particle edge case
            call sch_tp%init(2_I4B, "selftest sch_tp", iostat=ierr)
            call sch_tp%set_col(1_I4B, "id", ARROW_INT32, iostat=ierr)
            call sch_tp%set_col(2_I4B, "rh", ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)
            deallocate(id_arr, rh_arr)
            allocate(id_arr(0), rh_arr(3, 0))
            call wr_tp%open(tp_file, sch_tp, lappend=.false., iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 107_c_int; return; end if
            call wr_tp%begin_batch(0_I8B, iostat=ierr)
            call wr_tp%set_col(1_I4B, id_arr, iostat=ierr)
            call wr_tp%set_col(2_I4B, rh_arr, iostat=ierr)
            call wr_tp%write_batch("selftest wr_tp empty", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 108_c_int; return; end if
            call wr_tp%close(iostat=ierr)
            call sch_tp%destroy()

         else if (mode == 2_c_int) then
            ! Clean non-shrinking APPEND of Batch 2 while readers may still hold OS mmap views
            call sch_pl%init(5_I4B, iostat=ierr)
            call sch_pl%set_col(1_I4B, "id",    ARROW_INT32, iostat=ierr)
            call sch_pl%set_col(2_I4B, "name",  ARROW_UTF8, iostat=ierr)
            call sch_pl%set_col(3_I4B, "Gmass", ARROW_FLOAT64, iostat=ierr)
            call sch_pl%set_col(4_I4B, "rh",    ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)
            call sch_pl%set_col(5_I4B, "vh",    ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)

            call wr_pl%open(pl_file, sch_pl, lappend=.true., call_identifier="selftest clean append", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 201_c_int; return; end if
            allocate(id_arr(2), name_arr(2), gmass_arr(2), rh_arr(3, 2), vh_arr(3, 2))
            id_arr = [1_I4B, 4_I4B]
            name_arr(1) = "Target"
            name_arr(2) = "Newbody0000004"
            gmass_arr = [1.03e-7_DP, 7.0e-9_DP]
            rh_arr = reshape([-1.0_DP, 0.0_DP, 0.0_DP, -0.99_DP, 0.02_DP, 0.01_DP], [3, 2])
            vh_arr = reshape([0.0_DP, -6.28_DP, 0.0_DP, -0.1_DP, -6.30_DP, 0.05_DP], [3, 2])

            call wr_pl%begin_batch(2_I8B, iostat=ierr)
            call wr_pl%set_col(1_I4B, id_arr, iostat=ierr)
            call wr_pl%set_col(2_I4B, name_arr, iostat=ierr)
            call wr_pl%set_col(3_I4B, gmass_arr, iostat=ierr)
            call wr_pl%set_col(4_I4B, rh_arr, iostat=ierr)
            call wr_pl%set_col(5_I4B, vh_arr, iostat=ierr)
            call wr_pl%write_batch("selftest batch2", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 202_c_int; return; end if
            call wr_pl%close(iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 203_c_int; return; end if
            call sch_pl%destroy()

         else if (mode == 3_c_int) then
            ! Heal torn trailing bytes on APPEND, write transient Batch 3, truncate back to 2 batches, and O(1)-seek Batch 2
            call sch_pl%init(5_I4B, iostat=ierr)
            call sch_pl%set_col(1_I4B, "id",    ARROW_INT32, iostat=ierr)
            call sch_pl%set_col(2_I4B, "name",  ARROW_UTF8, iostat=ierr)
            call sch_pl%set_col(3_I4B, "Gmass", ARROW_FLOAT64, iostat=ierr)
            call sch_pl%set_col(4_I4B, "rh",    ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)
            call sch_pl%set_col(5_I4B, "vh",    ARROW_FIXED_LIST_F64, list_size=3_I4B, iostat=ierr)

            call wr_pl%open(pl_file, sch_pl, lappend=.true., call_identifier="selftest heal append", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 301_c_int; return; end if

            allocate(id_arr(2), name_arr(2), gmass_arr(2), rh_arr(3, 2), vh_arr(3, 2))
            ! Write a 3rd batch that will be truncated away (simulating RESTART from frame 2)
            call wr_pl%begin_batch(1_I8B, iostat=ierr)
            call wr_pl%set_col(1_I4B, [99_I4B], iostat=ierr)
            name_arr(1) = "TransientFuture"
            call wr_pl%set_col(2_I4B, name_arr(1:1), iostat=ierr)
            call wr_pl%set_col(3_I4B, [9.9e-5_DP], iostat=ierr)
            call wr_pl%set_col(4_I4B, reshape([9.0_DP, 9.0_DP, 9.0_DP], [3, 1]), iostat=ierr)
            call wr_pl%set_col(5_I4B, reshape([9.0_DP, 9.0_DP, 9.0_DP], [3, 1]), iostat=ierr)
            call wr_pl%write_batch("selftest batch3", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 302_c_int; return; end if
            call wr_pl%close(iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 303_c_int; return; end if
            call sch_pl%destroy()

            ! Truncate to keep only the first 2 batches
            call arrow_io_truncate_batches(pl_file, 2_I8B, "selftest truncate", iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 304_c_int; return; end if

            ! Open reader and seek directly to Batch 2 without reading Batch 1
            call rd%open(pl_file, nbatches=nbatches, ncols=ncols, iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 305_c_int; return; end if
            if (nbatches /= 2_I8B .or. ncols /= 5_I4B) then
               rc = 10_c_int
               call rd%close()
               return
            end if
            if (.not. rd%has_col("rh", col_type, list_size)) then
               rc = 11_c_int
               call rd%close()
               return
            end if
            if (col_type /= ARROW_FIXED_LIST_F64 .or. list_size /= 3_I4B) then
               rc = 12_c_int
               call rd%close()
               return
            end if

            call rd%read_batch(2_I8B, nrows=nrows, iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 306_c_int; call rd%close(); return; end if
            if (nrows /= 2_I8B) then
               rc = 13_c_int
               call rd%close()
               return
            end if

            id_arr = 0
            name_arr = ""
            gmass_arr = 0.0_DP
            rh_arr = 0.0_DP
            vh_arr = 0.0_DP
            call rd%get_col("id", id_arr, iostat=ierr)
            call rd%get_col("name", name_arr, iostat=ierr)
            call rd%get_col("Gmass", gmass_arr, iostat=ierr)
            call rd%get_col("rh", rh_arr, iostat=ierr)
            call rd%get_col("vh", vh_arr, iostat=ierr)
            call rd%close()
            if (ierr /= 0_I4B) then; rc = 307_c_int; return; end if

            if (any(id_arr /= [1_I4B, 4_I4B])) rc = 14_c_int
            if (trim(name_arr(1)) /= "Target" .or. trim(name_arr(2)) /= "Newbody0000004") rc = 15_c_int
            if (maxval(abs(gmass_arr - [1.03e-7_DP, 7.0e-9_DP])) > TOL_DP) rc = 16_c_int
            if (maxval(abs(rh_arr - reshape([-1.0_DP, 0.0_DP, 0.0_DP, -0.99_DP, 0.02_DP, 0.01_DP], [3, 2]))) > TOL_DP) &
               rc = 17_c_int
            if (maxval(abs(vh_arr - reshape([0.0_DP, -6.28_DP, 0.0_DP, -0.1_DP, -6.30_DP, 0.05_DP], [3, 2]))) > TOL_DP) &
               rc = 18_c_int

         else if (mode == 4_c_int) then
            ! 1. Read py_init_cond.arrows written by Python pyarrow.ipc
            call rd%open(py_file, nbatches=nbatches, ncols=ncols, iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 401_c_int; return; end if
            if (nbatches /= 1_I8B) then
               rc = 20_c_int
               call rd%close()
               return
            end if
            call rd%read_batch(1_I8B, nrows=nrows, iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 402_c_int; call rd%close(); return; end if
            if (nrows /= 3_I8B) then
               rc = 21_c_int
               call rd%close()
               return
            end if
            allocate(id_arr(3), name_arr(3), gmass_arr(3), rh_arr(3, 3))
            call rd%get_col("id", id_arr, iostat=ierr)
            call rd%get_col("name", name_arr, iostat=ierr)
            call rd%get_col("Gmass", gmass_arr, iostat=ierr)
            call rd%get_col("rh", rh_arr, iostat=ierr)
            call rd%close()
            if (ierr /= 0_I4B) then; rc = 403_c_int; return; end if

            if (any(id_arr /= [0_I4B, 1_I4B, 2_I4B])) rc = 22_c_int
            if (trim(name_arr(1)) /= "Sun" .or. trim(name_arr(2)) /= "Earth" .or. trim(name_arr(3)) /= "Mars") rc = 23_c_int
            if (abs(gmass_arr(1) - 39.4784176_DP) > TOL_DP) rc = 24_c_int
            if (abs(rh_arr(1, 2) - 1.0_DP) > TOL_DP .or. abs(rh_arr(2, 3) - 1.524_DP) > TOL_DP) rc = 25_c_int

            ! 2. Verify ARROW_FLOAT32 / ARROW_FIXED_LIST_F32 downcast & upcast round-trip
            call sch_f32%init(2_I4B, iostat=ierr)
            call sch_f32%set_col(1_I4B, "Gmass", ARROW_FLOAT32, iostat=ierr)
            call sch_f32%set_col(2_I4B, "rh",    ARROW_FIXED_LIST_F32, list_size=3_I4B, iostat=ierr)
            call wr_f32%open(f32_file, sch_f32, lappend=.false., iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 404_c_int; return; end if
            call wr_f32%begin_batch(3_I8B, iostat=ierr)
            call wr_f32%set_col(1_I4B, gmass_arr, iostat=ierr)
            call wr_f32%set_col(2_I4B, rh_arr, iostat=ierr)
            call wr_f32%write_batch(iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 405_c_int; return; end if
            call wr_f32%close(iostat=ierr)
            call sch_f32%destroy()

            gmass_arr = 0.0_DP
            rh_arr = 0.0_DP
            call rd%open(f32_file, iostat=ierr)
            if (ierr /= 0_I4B) then; rc = 406_c_int; return; end if
            call rd%read_batch(1_I8B, nrows=nrows, iostat=ierr)
            call rd%get_col("Gmass", gmass_arr, iostat=ierr)
            call rd%get_col("rh", rh_arr, iostat=ierr)
            call rd%close()
            if (ierr /= 0_I4B) then; rc = 407_c_int; return; end if

            if (abs(gmass_arr(1) - 39.4784176_DP) > 1.0e-5_DP) rc = 26_c_int
            if (abs(rh_arr(2, 3) - 1.524_DP) > TOL_SP) rc = 27_c_int
         end if

         return
      end function bindings_arrow_io_selftest


      subroutine bindings_elliptic_jacobi(n, u, m, mc, sn, cn, dn, am) bind(c, name="bindings_elliptic_jacobi")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `elliptic_jacobi`, element by element: sn, cn, dn and the amplitude am(u | m)
         implicit none
         integer(c_int), value,        intent(in)  :: n  !! Number of values
         real(c_double), dimension(n), intent(in)  :: u  !! Argument
         real(c_double), dimension(n), intent(in)  :: m  !! Parameter k^2
         real(c_double), dimension(n), intent(in)  :: mc !! Complementary parameter 1 - k^2
         real(c_double), dimension(n), intent(out) :: sn, cn, dn, am !! Jacobi functions and the amplitude
         integer(I4B) :: i, j
         real(DP) :: phir

         do i = 1, n
            call elliptic_jacobi(real(u(i), DP), real(m(i), DP), real(mc(i), DP), elliptic_k(real(mc(i), DP)), sn(i), &
                                 cn(i), dn(i), j, phir)
            am(i) = j * PI + phir
         end do
      end subroutine bindings_elliptic_jacobi

      subroutine bindings_elliptic_integrals(n, x, y, z, p, phi, nc, m, mc, rf, rj, f, pi3, pic) &
            bind(c, name="bindings_elliptic_integrals")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for the elliptic integrals, element by element: Carlson's R_F(x, y, z) and R_J(x, y, z, p),
         !! and Legendre's F(phi | m), Pi(phi, n | m) for |phi| <= pi/2 and the complete Pi(n | m)
         implicit none
         integer(c_int), value,        intent(in)  :: n                 !! Number of values
         real(c_double), dimension(n), intent(in)  :: x, y, z, p        !! Carlson arguments
         real(c_double), dimension(n), intent(in)  :: phi, nc, m, mc    !! Legendre amplitude, characteristic, parameter
         real(c_double), dimension(n), intent(out) :: rf, rj, f, pi3, pic !! The integrals

         rf(:) = elliptic_rf(real(x, DP), real(y, DP), real(z, DP))
         rj(:) = elliptic_rj(real(x, DP), real(y, DP), real(z, DP), real(p, DP))
         f(:) = elliptic_f_reduced(real(phi, DP), real(m, DP), real(mc, DP))
         pi3(:) = elliptic_pi_reduced(real(phi, DP), real(nc, DP), real(m, DP), real(mc, DP))
         pic(:) = elliptic_pi_complete(real(nc, DP), real(mc, DP))
      end subroutine bindings_elliptic_integrals

      subroutine bindings_rigid_body_free_flow(n, Ip, q, omega, dt) bind(c, name="bindings_rigid_body_free_flow")
         !! author: David A. Minton
         !!
         !! C-callable wrapper for `rigid_body_free_flow`: advances n torque-free bodies, each by its own dt
         implicit none
         integer(c_int), value,          intent(in)    :: n     !! Number of bodies
         real(c_double), dimension(3,n), intent(in)    :: Ip    !! Principal moments
         real(c_double), dimension(4,n), intent(inout) :: q     !! Attitude quaternions, body to inertial
         real(c_double), dimension(3,n), intent(inout) :: omega !! Body-frame angular velocities
         real(c_double), dimension(n),   intent(in)    :: dt    !! Time steps
         integer(I4B) :: i

         do i = 1, n
            call rigid_body_free_flow(Ip(:,i), q(:,i), omega(:,i), dt(i))
         end do
      end subroutine bindings_rigid_body_free_flow

      subroutine bindings_mesh_recoil(nvert, nface, vert, face, nray, nsun, sun, force, torque, incident, view, ierr) &
         bind(c, name="bindings_mesh_recoil")
         !! author: David A. Minton
         !!
         !! C-callable access to the photon forces and torques on a mesh without thermal inertia that swiftest_facet_radiation
         !! applies, under every choice of FACET_SELF_INTERACTION at once, so that they share their shadow rays. Forces are per
         !! unit F / c, with F the flux of the source, and so have units of area, and torques of volume.
         use body_shape
         implicit none
         integer(c_int), value,                 intent(in)  :: nvert    !! Number of vertices
         integer(c_int), value,                 intent(in)  :: nface    !! Number of faces
         real(c_double), dimension(3,nvert),    intent(in)  :: vert     !! Vertices about the centre of mass
         integer(c_int), dimension(3,nface),    intent(in)  :: face     !! Vertices of each face, counted from 0
         integer(c_int), value,                 intent(in)  :: nray     !! Rays traced from each face for the view factors
         integer(c_int), value,                 intent(in)  :: nsun     !! Number of directions of the source
         real(c_double), dimension(3,nsun),     intent(in)  :: sun      !! Unit vectors toward it
         real(c_double), dimension(3,0:3,nsun), intent(out) :: force    !! Force of the light leaving, for each choice
         real(c_double), dimension(3,0:3,nsun), intent(out) :: torque   !! Its torque
         real(c_double), dimension(6,0:1,nsun), intent(out) :: incident !! Force and torque of the light landing, without
                                                                        !! and with shadows
         real(c_double), dimension(nface),      intent(out) :: view     !! Fraction of the light leaving each face that lands
                                                                        !! on the others
         integer(c_int),                        intent(out) :: ierr     !! 0 on success
         ! Internals
         type(body_shape_mesh)     :: mesh
         type(body_shape_exchange) :: exchange
         character(len=STRMAX)     :: errmsg
         real(DP), dimension(:),   allocatable :: q, open
         real(DP), dimension(:,:), allocatable :: x
         real(DP), dimension(6)    :: bare
         real(DP), dimension(NDIM) :: df
         integer(I4B) :: f, s

         force(:,:,:) = 0.0_DP
         torque(:,:,:) = 0.0_DP
         incident(:,:,:) = 0.0_DP
         view(:) = 0.0_DP
         call mesh%setup(vert, face + 1, 0_I4B, ierr, errmsg)
         if (ierr /= 0) return
         call exchange%setup(mesh, nray)
         allocate(q(nface), open(nface), x(NDIM, nface))
         do f = 1, nface
            x(:, f) = (mesh%tri(1:3, f) + mesh%tri(4:6, f) + mesh%tri(7:9, f)) / 3.0_DP
            view(mesh%fid(f)) = 1.0_DP - exchange%sky(f)
         end do
         do s = 1, nsun
            !$omp parallel do schedule(dynamic, 256) default(none) private(f) shared(nface, mesh, q, open, sun, s, x)
            do f = 1, nface
               open(f) = max(0.0_DP, dot_product(mesh%pnorm(1:3, f), sun(:, s)))
               q(f) = open(f)
               if (q(f) <= 0.0_DP) cycle
               if (mesh%shadowed(f, x(:, f), sun(:, s))) q(f) = 0.0_DP
            end do
            !$omp end parallel do
            do f = 1, nface
               if (open(f) <= 0.0_DP) cycle
               df(:) = -exchange%area(f) * sun(:, s)
               incident(1:3, 0, s) = incident(1:3, 0, s) + open(f) * df(:)
               incident(4:6, 0, s) = incident(4:6, 0, s) + open(f) * (x(:, f) .cross. df(:))
               incident(1:3, 1, s) = incident(1:3, 1, s) + q(f) * df(:)
               incident(4:6, 1, s) = incident(4:6, 1, s) + q(f) * (x(:, f) .cross. df(:))
               bare(1:3) = -2.0_DP / 3.0_DP * mesh%pnorm(1:3, f)
               bare(4:6) = x(:, f) .cross. bare(1:3)
               call add(0, open(f), bare)
               call add(1, q(f), bare)
               call add(2, q(f), exchange%recoil(:, f))
               call add(3, q(f), exchange%recoil_all(:, f))
            end do
         end do

         return

      contains

         subroutine add(m, flux, recoil)
            !! Adds the recoil of a face
            implicit none
            integer(I4B),           intent(in) :: m      !! The choice
            real(DP),               intent(in) :: flux   !! Flux landing on the face
            real(DP), dimension(6), intent(in) :: recoil !! Recoil per unit area and flux

            force(:, m, s) = force(:, m, s) + exchange%area(f) * flux * recoil(1:3)
            torque(:, m, s) = torque(:, m, s) + exchange%area(f) * flux * recoil(4:6)
         end subroutine add

      end subroutine bindings_mesh_recoil

end module bindings_module
