! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module rigid_body
   !! author: David A. Minton
   !!
   !! Exact torque-free motion of a rigid body, for use as the free-rotation flow of a Lie-Poisson splitting in which the
   !! torques are applied as kicks (Celledoni, Fasso, Safstrom & Zanna 2008, SIAM J. Sci. Comput. 30, 2084).
   !!
   !! The attitude is a unit quaternion q = (q0, q1, q2, q3) whose rotation matrix E(q) (their Eq. 2.11) takes body-frame
   !! vectors to the inertial frame, so that the attitude evolves as dq/dt = q omega / 2 with omega the body-frame angular
   !! velocity (their Eq. 2.15). The angular momentum in the body frame is m = I omega with I = diag(Ip).
   !!
   !! The flow is computed as Q(t) = Q(0) P(0)^T Y(psi) P(t) (their Proposition 2.2), where P(t) takes the unit angular
   !! momentum m(t) to e3 and Y is a rotation about e3. P is built from the reference axis e_r that m does not circulate
   !! around (r = 3 when m circulates around the axis of the smallest moment, r = 1 around the largest), with
   !! v = m x e_r / |m x e_r|, w = m x v, which gives the van Zon & Schofield (2007) form of the angle,
   !! dpsi/dtau = (2 T I_r - m_r^2) / (I_r (1 - m_r^2)) (their Section 2.6, generalised to either reference axis),
   !! integrated with the elliptic integral of the third kind. m(t) is the Jacobi elliptic solution of their
   !! Proposition 2.1. Bodies rotating about a principal axis, and bodies with two or three equal moments, take closed
   !! forms with trigonometric functions only.
   use globals
   use elliptic
   implicit none
   private
   public :: rigid_body_free_flow, rigid_body_core_friction, rigid_body_core_energy2, rigid_body_quat_to_matrix, &
             rigid_body_tensor_six, rigid_body_tensor_nine, &
             rigid_body_matrix_to_quat, rigid_body_quat_mul, &
             rigid_body_axis_quat, rigid_body_momentum_energy, rigid_body_has_attitude, rigid_body_inertia, &
             rigid_body_figure_field, rigid_body_figure_potential, rigid_body_principal_matrix, rigid_body_free_flow_framed, &
             rigid_body_stokes_inertia, rigid_body_inertia_stokes, rigid_body_principal_axes, rigid_body_free_flow_momentum, &
             rigid_body_spin_moment, &
             rigid_body_tensor_pull

contains

   pure function rigid_body_quat_mul(p, q) result(r)
      !! author: David A. Minton
      !!
      !! Quaternion product p q (Celledoni et al. 2008, Eq. 2.10).
      implicit none
      real(DP), dimension(4), intent(in) :: p, q !! Left and right factors, scalar part first
      real(DP), dimension(4)             :: r    !! Product p q

      r(1) = p(1) * q(1) - p(2) * q(2) - p(3) * q(3) - p(4) * q(4)
      r(2) = p(1) * q(2) + q(1) * p(2) + p(3) * q(4) - p(4) * q(3)
      r(3) = p(1) * q(3) + q(1) * p(3) + p(4) * q(2) - p(2) * q(4)
      r(4) = p(1) * q(4) + q(1) * p(4) + p(2) * q(3) - p(3) * q(2)
   end function rigid_body_quat_mul


   pure function rigid_body_axis_quat(axis, angle) result(q)
      !! author: David A. Minton
      !!
      !! Unit quaternion of a rotation by angle (radians) about the unit vector axis.
      implicit none
      real(DP), dimension(3), intent(in) :: axis  !! Unit rotation axis
      real(DP),               intent(in) :: angle !! Rotation angle (rad)
      real(DP), dimension(4)             :: q     !! Unit quaternion of the rotation, scalar part first

      q(1) = cos(angle / 2)
      q(2:4) = axis(:) * sin(angle / 2)
   end function rigid_body_axis_quat


   pure function rigid_body_has_attitude(q, Ip) result(lhas)
      !! author: David A. Minton
      !!
      !! True if a body rotates as a rigid body: it has an attitude (a nonzero quaternion) and positive principal moments
      implicit none
      ! Arguments
      real(DP), dimension(4), intent(in) :: q    !! Attitude quaternion, zero if none
      real(DP), dimension(3), intent(in) :: Ip   !! Principal moments of inertia, per $m R^2$
      ! Result
      logical                            :: lhas !! True if the body has an attitude and positive principal moments

      lhas = any(q(:) /= 0.0_DP) .and. all(Ip(:) > 0.0_DP)

      return
   end function rigid_body_has_attitude


   pure function rigid_body_inertia(a, Ip) result(inertia)
      !! author: David A. Minton
      !!
      !! The inertia tensor $A \, \mathrm{diag}(I_p) A^T$ in the inertial frame, per $m R^2$
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in) :: a       !! Rotation matrix from the body frame to the inertial frame
      real(DP), dimension(3),   intent(in) :: Ip      !! Principal moments of inertia, per $m R^2$
      ! Result
      real(DP), dimension(3,3)             :: inertia !! Inertia tensor per $m R^2$, inertial frame
      ! Internals
      integer(I4B) :: k

      do k = 1, 3
         inertia(:, k) = matmul(a(:, :), Ip(:) * a(k, :))
      end do

      return
   end function rigid_body_inertia


   pure function rigid_body_principal_matrix(q, pq) result(a)
      !! author: David A. Minton
      !!
      !! The rotation matrix from a body's principal frame to the inertial frame, $E(q) E(p)$, from the attitude q of its
      !! body frame and the attitude p of its principal frame in the body frame (zero when the two frames are the same)
      implicit none
      ! Arguments
      real(DP), dimension(4), intent(in) :: q  !! Attitude quaternion of the body frame
      real(DP), dimension(4), intent(in) :: pq !! Quaternion of the principal frame in the body frame, zero if the same
      ! Result
      real(DP), dimension(3,3)           :: a  !! Rotation matrix, principal frame to inertial frame

      if (all(pq(:) == 0.0_DP)) then
         a = rigid_body_quat_to_matrix(q)
      else
         a = rigid_body_quat_to_matrix(rigid_body_quat_mul(q, pq))
      end if

      return
   end function rigid_body_principal_matrix


   pure subroutine rigid_body_free_flow_framed(Ip, pq, q, omega, dt)
      !! author: David A. Minton
      !!
      !! The torque-free flow (rigid_body_free_flow) of a body whose attitude q is that of a body frame in which the
      !! principal frame has the attitude pq (zero when the two frames are the same)
      implicit none
      ! Arguments
      real(DP), dimension(3), intent(in)    :: Ip    !! Principal moments of inertia, per $m R^2$
      real(DP), dimension(4), intent(in)    :: pq    !! Quaternion of the principal frame in the body frame, or zero
      real(DP), dimension(4), intent(inout) :: q     !! Attitude quaternion of the body frame
      real(DP), dimension(3), intent(inout) :: omega !! Angular velocity in the principal frame
      real(DP),               intent(in)    :: dt    !! Time step
      ! Internals
      real(DP), dimension(4) :: qp

      if (all(pq(:) == 0.0_DP)) then
         call rigid_body_free_flow(Ip, q, omega, dt)
         return
      end if
      qp = rigid_body_quat_mul(q, pq)
      call rigid_body_free_flow(Ip, qp, omega, dt)
      q = rigid_body_quat_mul(qp, [pq(1), -pq(2:4)])
      q = q / norm2(q)

      return
   end subroutine rigid_body_free_flow_framed


   pure subroutine rigid_body_free_flow_momentum(Ip, pq, q, L, dt, mu, kspin)
      !! author: David A. Minton
      !!
      !! The torque-free flow (rigid_body_free_flow_framed) of a body with the angular momentum L, in the moments Ip, whose
      !! principal frame has the attitude pq in the body frame, plus the moment m = mu + kspin w^2 in every direction. L is
      !! kept, and the angular velocity w is that of L in those moments, so a body can turn in moments other than those of
      !! its whole figure (figure_drift_frame). The moment m is that of a part that follows the spin w, so it is
      !! found from L, the solution of m = mu + kspin |w|^2 with w_i = L_i / (Ip_i + m) by Newton's method.
      implicit none
      ! Arguments
      real(DP), dimension(3), intent(in)    :: Ip    !! Principal moments of inertia, per $m R^2$
      real(DP), dimension(4), intent(in)    :: pq    !! Quaternion of the principal frame in the body frame, or zero
      real(DP), dimension(4), intent(inout) :: q     !! Attitude quaternion of the body frame
      real(DP), dimension(3), intent(in)    :: L     !! Angular momentum per $m R^2$, inertial frame
      real(DP),               intent(in)    :: dt    !! Time step
      real(DP),               intent(in)    :: mu    !! The part of the added moment that does not follow the spin
      real(DP),               intent(in)    :: kspin !! The added moment per square of the spin
      ! Internals
      real(DP), dimension(3,3) :: a
      real(DP), dimension(3)   :: w, lp, im

      a = rigid_body_principal_matrix(q, pq)
      lp(:) = matmul(L, a)
      im(:) = Ip(:) + rigid_body_spin_moment(Ip, lp, mu, kspin)
      w(:) = lp(:) / im(:)
      call rigid_body_free_flow_framed(im, pq, q, w, dt)

      return
   end subroutine rigid_body_free_flow_momentum


   pure real(DP) function rigid_body_spin_moment(Ip, lp, mu, kspin) result(m)
      !! author: David A. Minton
      !!
      !! The moment m = mu + kspin w^2, added in every direction to the principal moments Ip, of a part that follows the
      !! spin w of a body whose angular momentum is lp in the principal frame: the solution of m = mu + kspin |w|^2 with
      !! w_i = lp_i / (Ip_i + m), by Newton's method (rigid_body_free_flow_momentum)
      implicit none
      real(DP), dimension(3), intent(in) :: Ip    !! Principal moments of inertia, per $m R^2$
      real(DP), dimension(3), intent(in) :: lp    !! Angular momentum per $m R^2$, principal frame
      real(DP),               intent(in) :: mu    !! The part of the moment that does not follow the spin
      real(DP),               intent(in) :: kspin !! The moment per square of the spin
      real(DP), dimension(3) :: im
      real(DP)               :: dm
      integer(I4B)           :: iter

      m = mu + kspin * sum((lp(:) / (Ip(:) + mu))**2)
      if (kspin == 0.0_DP) return
      do iter = 1, ROUNDOFF_MAXITER
         im(:) = Ip(:) + m
         dm = (m - mu - kspin * sum((lp(:) / im(:))**2)) / (1 + 2 * kspin * sum(lp(:)**2 / im(:)**3))
         m = m - dm
         if (abs(dm) <= ROUNDOFF_TOL * maxval(Ip)) exit
      end do
   end function rigid_body_spin_moment


   pure subroutine rigid_body_tensor_pull(gmr2, inertia, d, wt, acc, torque, mask)
      !! author: David A. Minton
      !!
      !! The pull of the degree-2 field of an inertia tensor (rigid_body_figure_field) on point masses at d relative to the
      !! body, and their torque on it, $-\sum_k w_k \, \mathbf{d}_k \times \mathbf{a}_k$. The field is linear in the
      !! tensor, so this also gives the change of the pull and the torque with a change of the tensor. With the weights the
      !! masses of the points, the torque is that on the body; with them per $m R^2$, it is per $m R^2$.
      implicit none
      ! Arguments
      real(DP),                 intent(in)  :: gmr2    !! $G m R^2$ of the body
      real(DP), dimension(3,3), intent(in)  :: inertia !! Inertia tensor per $m R^2$, inertial frame
      real(DP), dimension(:,:), intent(in)  :: d       !! Positions of the points relative to the body
      real(DP), dimension(:),   intent(in)  :: wt      !! Their weights in the torque
      real(DP), dimension(:,:), intent(out) :: acc     !! Accelerations of the points (zero for those not in mask)
      real(DP), dimension(3),   intent(out) :: torque  !! Torque on the body
      logical,  dimension(:),   intent(in), optional :: mask !! Points that pull (default all)
      ! Internals
      integer(I4B) :: k
      real(DP), dimension(3) :: dk, f

      torque(:) = 0.0_DP
      do k = 1, size(d, 2)
         acc(:, k) = 0.0_DP
         if (present(mask)) then
            if (.not. mask(k)) cycle
         end if
         dk(:) = d(:, k)
         f(:) = rigid_body_figure_field(inertia, dk)
         acc(:, k) = gmr2 * f(:)
         torque(1) = torque(1) - wt(k) * (d(2, k) * acc(3, k) - d(3, k) * acc(2, k))
         torque(2) = torque(2) - wt(k) * (d(3, k) * acc(1, k) - d(1, k) * acc(3, k))
         torque(3) = torque(3) - wt(k) * (d(1, k) * acc(2, k) - d(2, k) * acc(1, k))
      end do

      return
   end subroutine rigid_body_tensor_pull


   pure function rigid_body_stokes_inertia(c2) result(inertia)
      !! author: David A. Minton
      !!
      !! The traceless part of the inertia tensor, per $m R^2$ in the body frame, given by the unnormalized degree-2
      !! gravity coefficients (C20, C21, S21, C22, S22) with reference radius R (MacCullagh's formula, e.g. Lambeck 1980):
      !! $I_{11} = C_{20}/3 - 2 C_{22}$, $I_{22} = C_{20}/3 + 2 C_{22}$, $I_{33} = -2 C_{20}/3$, $I_{12} = -2 S_{22}$,
      !! $I_{13} = -C_{21}$, $I_{23} = -S_{21}$. The mean moment, which the field does not fix, is left to the caller.
      implicit none
      ! Arguments
      real(DP), dimension(5), intent(in) :: c2      !! C20, C21, S21, C22, S22, unnormalized
      ! Result
      real(DP), dimension(3,3)           :: inertia !! Traceless part of the inertia tensor per $m R^2$, body frame

      inertia(1, 1) = c2(1) / 3 - 2 * c2(4)
      inertia(2, 2) = c2(1) / 3 + 2 * c2(4)
      inertia(3, 3) = -2 * c2(1) / 3
      inertia(1, 2) = -2 * c2(5)
      inertia(1, 3) = -c2(2)
      inertia(2, 3) = -c2(3)
      inertia(2, 1) = inertia(1, 2)
      inertia(3, 1) = inertia(1, 3)
      inertia(3, 2) = inertia(2, 3)

      return
   end function rigid_body_stokes_inertia


   pure function rigid_body_inertia_stokes(inertia) result(c2)
      !! author: David A. Minton
      !!
      !! The unnormalized degree-2 gravity coefficients (C20, C21, S21, C22, S22) of an inertia tensor per $m R^2$ in the
      !! body frame, the inverse of rigid_body_stokes_inertia: only the traceless part of the tensor has a field.
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in) :: inertia !! Symmetric inertia tensor in the body frame
      ! Result
      real(DP), dimension(5)               :: c2      !! C20, C21, S21, C22, S22, unnormalized

      c2(1) = (inertia(1, 1) + inertia(2, 2)) / 2 - inertia(3, 3)
      c2(2) = -inertia(1, 3)
      c2(3) = -inertia(2, 3)
      c2(4) = (inertia(2, 2) - inertia(1, 1)) / 4
      c2(5) = -inertia(1, 2) / 2

      return
   end function rigid_body_inertia_stokes


   pure subroutine rigid_body_principal_axes(inertia, Ip, pq)
      !! author: David A. Minton
      !!
      !! The principal moments and axes of a symmetric inertia tensor given in the body frame, by cyclic Jacobi rotations
      !! (Golub & Van Loan, Matrix Computations, Sec. 8.5). Each axis is labeled by the body axis it is closest to and
      !! points along it, so that a diagonal tensor gives its own diagonal and no rotation (pq zero); otherwise pq is the
      !! quaternion of the principal frame in the body frame.
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in)  :: inertia !! Symmetric inertia tensor in the body frame
      real(DP), dimension(3),   intent(out) :: Ip      !! Principal moments
      real(DP), dimension(4),   intent(out) :: pq      !! Quaternion of the principal frame in the body frame, or zero
      ! Internals
      real(DP), dimension(3,3) :: m, v, vs
      real(DP)                 :: theta, t, c, s, off, scale
      integer(I4B)             :: sweep, p, r, k, j
      integer(I4B), dimension(3) :: label
      logical, dimension(3)    :: lfree

      m = inertia
      v = 0.0_DP
      do k = 1, 3
         v(k, k) = 1.0_DP
      end do
      scale = sqrt(sum(m**2))
      do sweep = 1, 50
         off = m(1, 2)**2 + m(1, 3)**2 + m(2, 3)**2
         if (off <= (epsilon(1.0_DP) * scale)**2) exit
         do p = 1, 2
            do r = p + 1, 3
               if (m(p, r) == 0.0_DP) cycle
               ! A rotation by less than the round-off of the axes would only zero the element: zero it
               if (abs(m(p, r)) <= 0.5_DP * epsilon(1.0_DP) * abs(m(r, r) - m(p, p))) then
                  m(p, r) = 0.0_DP
                  m(r, p) = 0.0_DP
                  cycle
               end if
               theta = (m(r, r) - m(p, p)) / (2 * m(p, r))
               t = sign(1.0_DP, theta) / (abs(theta) + sqrt(theta**2 + 1))
               c = 1 / sqrt(t**2 + 1)
               s = t * c
               call rotate(m, v, p, r, c, s)
            end do
         end do
      end do

      ! Label each principal axis by the body axis it is closest to
      lfree(:) = .true.
      do k = 1, 3
         j = maxloc(abs(v(k, :)), dim=1, mask=lfree)
         label(k) = j
         lfree(j) = .false.
      end do
      do k = 1, 3
         vs(:, k) = v(:, label(k))
         if (vs(k, k) < 0.0_DP) vs(:, k) = -vs(:, k)
         Ip(k) = m(label(k), label(k))
      end do
      ! A right-handed frame
      if (dot_product(vs(:, 3), [vs(2, 1) * vs(3, 2) - vs(3, 1) * vs(2, 2), vs(3, 1) * vs(1, 2) - vs(1, 1) * vs(3, 2), &
                                 vs(1, 1) * vs(2, 2) - vs(2, 1) * vs(1, 2)]) < 0.0_DP) vs(:, 3) = -vs(:, 3)
      if (all(vs(1, 2:3) == 0.0_DP) .and. all(vs(2, [1, 3]) == 0.0_DP) .and. all(vs(3, 1:2) == 0.0_DP)) then
         pq(:) = 0.0_DP
      else
         pq = rigid_body_matrix_to_quat(vs)
      end if

      return

   contains

      pure subroutine rotate(m, v, p, r, c, s)
         !! author: David A. Minton
         !!
         !! Apply the Jacobi rotation in the (p, r) plane that zeroes m(p, r), and accumulate it in v
         implicit none
         real(DP), dimension(3,3), intent(inout) :: m, v !! Symmetric matrix being diagonalized, and the accumulated rotation
         integer(I4B),             intent(in)    :: p, r !! Indices of the rotation plane
         real(DP),                 intent(in)    :: c, s !! Cosine and sine of the rotation angle
         real(DP), dimension(3) :: mp, mr
         real(DP)               :: app, arr, apr

         app = m(p, p)
         arr = m(r, r)
         apr = m(p, r)
         mp(:) = m(:, p)
         mr(:) = m(:, r)
         m(:, p) = c * mp(:) - s * mr(:)
         m(:, r) = s * mp(:) + c * mr(:)
         m(p, :) = m(:, p)
         m(r, :) = m(:, r)
         m(p, p) = c**2 * app - 2 * c * s * apr + s**2 * arr
         m(r, r) = s**2 * app + 2 * c * s * apr + c**2 * arr
         m(p, r) = 0.0_DP
         m(r, p) = 0.0_DP
         mp(:) = v(:, p)
         mr(:) = v(:, r)
         v(:, p) = c * mp(:) - s * mr(:)
         v(:, r) = s * mp(:) + c * mr(:)

         return
      end subroutine rotate

   end subroutine rigid_body_principal_axes


   pure function rigid_body_figure_field(inertia, d) result(f)
      !! author: David A. Minton
      !!
      !! The acceleration, per $G m R^2$, of a point at $\mathbf{d}$ from a body in the degree-2 field of its figure
      !! (MacCullagh's formula), the gradient of rigid_body_figure_potential:
      !! $\mathbf{f} = -\frac{3}{2 d^5} \left[ (\mathrm{tr} I) \mathbf{d} + 2 I \mathbf{d}
      !! - 5 \frac{\mathbf{d} \cdot I \mathbf{d}}{d^2} \mathbf{d} \right]$.
      !! An isotropic tensor gives none. The body feels $-m_p$ times the acceleration of a point mass $m_p$, and the torque
      !! on it about its center is $-m_p \, \mathbf{d} \times$ that acceleration, which for a point mass is
      !! $3 G m_p \, \mathbf{d} \times (I \mathbf{d}) / d^5$.
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in) :: inertia !! Inertia tensor per $m R^2$, inertial frame
      real(DP), dimension(3),   intent(in) :: d       !! Position of the point relative to the body
      ! Result
      real(DP), dimension(3)               :: f       !! Acceleration of the point per $G m R^2$, inertial frame
      ! Internals
      real(DP), dimension(3) :: id
      real(DP)               :: d2

      f(:) = 0.0_DP
      d2 = dot_product(d, d)
      if (d2 <= 0.0_DP) return
      id(:) = matmul(inertia, d)
      f(:) = (-1.5_DP / (d2 * d2 * sqrt(d2))) * ((inertia(1, 1) + inertia(2, 2) + inertia(3, 3)) * d(:) + 2 * id(:) &
                                                 - 5 * dot_product(d, id) / d2 * d(:))

      return
   end function rigid_body_figure_field


   pure function rigid_body_figure_potential(inertia, d) result(phi)
      !! author: David A. Minton
      !!
      !! The potential, per $G m R^2$ and per unit mass, of a point at $\mathbf{d}$ from a body in the degree-2 field of its
      !! figure (MacCullagh's formula): $\phi = -\left[\mathrm{tr} I - 3 \, \hat{\mathbf{d}} \cdot I
      !! \hat{\mathbf{d}} \right] / (2 d^3)$
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in) :: inertia !! Inertia tensor per $m R^2$, inertial frame
      real(DP), dimension(3),   intent(in) :: d       !! Position of the point relative to the body
      ! Result
      real(DP)                             :: phi     !! Potential per $G m R^2$ and per unit mass
      ! Internals
      real(DP) :: d2

      phi = 0.0_DP
      d2 = dot_product(d, d)
      if (d2 <= 0.0_DP) return
      phi = -0.5_DP * (inertia(1, 1) + inertia(2, 2) + inertia(3, 3) - 3 * dot_product(d, matmul(inertia, d)) / d2) &
            / (d2 * sqrt(d2))

      return
   end function rigid_body_figure_potential


   pure subroutine rigid_body_momentum_energy(a, Ip, w, L, ke2)
      !! author: David A. Minton
      !!
      !! The spin angular momentum $A (I_p \circ \boldsymbol\omega)$ (inertial frame) and twice the rotational energy
      !! $\boldsymbol\omega \cdot (I_p \circ \boldsymbol\omega)$ of a rigid body, both per $m R^2$, from its
      !! body-frame angular velocity: the full inertia tensor, which the energy, the angular momentum and the ledger use.
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in)  :: a   !! Rotation matrix from the body frame to the inertial frame
      real(DP), dimension(3),   intent(in)  :: Ip  !! Principal moments of inertia, per $m R^2$
      real(DP), dimension(3),   intent(in)  :: w   !! Angular velocity in the body frame (rad per time unit)
      real(DP), dimension(3),   intent(out) :: L   !! Spin angular momentum per $m R^2$, inertial frame
      real(DP),                 intent(out) :: ke2 !! Twice the rotational energy per $m R^2$

      L(:) = matmul(a, Ip(:) * w(:))
      ke2 = dot_product(w, Ip(:) * w(:))

      return
   end subroutine rigid_body_momentum_energy


   pure subroutine rigid_body_core_friction(Im, c, kc, w, wc, h)
      !! author: David A. Minton
      !!
      !! Friction at the boundary of a spherical fluid core over a time h, the torque k_c (w_m - w_c) of Ragazzo et al.
      !! (2022, CeMDA 134, 10, Eqs. 3.17-3.19) between the mantle and the core, with the mantle at a fixed attitude:
      !! \( \dot\pi_c = k_c (\omega_m - \omega_c) = -\dot\pi_m \). In the principal frame of the mantle, of moments
      !! I_m, the core angular momentum \( \pi_c = c \omega_c \) relaxes exactly toward the shared rotation,
      !! \( \pi_{c,k} \to c L_k / (I_{m,k} + c) \), at the rate \( k_c (1 / I_{m,k} + 1 / c) \), keeping the total
      !! \( L = I_m \omega_m + c \omega_c \). Everything is per m R^2.
      implicit none
      ! Arguments
      real(DP), dimension(3), intent(in)    :: Im !! Principal moments of the mantle
      real(DP),               intent(in)    :: c  !! Moment of the core
      real(DP),               intent(in)    :: kc !! Friction coefficient k_c (per time unit)
      real(DP), dimension(3), intent(inout) :: w  !! Angular velocity of the mantle, its principal frame
      real(DP), dimension(3), intent(inout) :: wc !! Angular velocity of the core, the same frame
      real(DP),               intent(in)    :: h  !! Time
      ! Internals
      real(DP), dimension(3) :: L, pc, pstar

      L(:) = Im(:) * w(:) + c * wc(:)
      pstar(:) = c * L(:) / (Im(:) + c)
      pc(:) = pstar(:) + (c * wc(:) - pstar(:)) * exp(-kc * (1 / Im(:) + 1 / c) * h)
      wc(:) = pc(:) / c
      w(:) = (L(:) - pc(:)) / Im(:)

      return
   end subroutine rigid_body_core_friction


   pure function rigid_body_core_energy2(Im, c, w, wc) result(e2)
      !! author: David A. Minton
      !!
      !! Twice the rotational energy, per $m R^2$, of a body with a spherical fluid core: $w \cdot I_m w + c\, w_c \cdot w_c$,
      !! the energy that the friction at the core-mantle boundary (rigid_body_core_friction) takes
      implicit none
      ! Arguments
      real(DP), dimension(3), intent(in) :: Im !! Principal moments of the mantle, per $m R^2$
      real(DP),               intent(in) :: c  !! Moment of the core, per $m R^2$
      real(DP), dimension(3), intent(in) :: w  !! Angular velocity of the mantle, principal frame
      real(DP), dimension(3), intent(in) :: wc !! Angular velocity of the core, principal frame
      ! Result
      real(DP)                           :: e2 !! Twice the rotational energy, per $m R^2$

      e2 = dot_product(w, Im * w) + c * dot_product(wc, wc)
   end function rigid_body_core_energy2


   pure function rigid_body_tensor_six(t) result(v)
      !! author: David A. Minton
      !!
      !! The six components (xx, yy, zz, xy, xz, yz) of a symmetric tensor, as the output files and the state of IAS15
      !! hold it
      implicit none
      ! Arguments
      real(DP), dimension(3,3), intent(in) :: t !! Symmetric tensor
      ! Result
      real(DP), dimension(6)               :: v !! Components (xx, yy, zz, xy, xz, yz)

      v(:) = [t(1, 1), t(2, 2), t(3, 3), t(1, 2), t(1, 3), t(2, 3)]
   end function rigid_body_tensor_six


   pure function rigid_body_tensor_nine(v) result(t)
      !! author: David A. Minton
      !!
      !! The symmetric tensor with the six components (xx, yy, zz, xy, xz, yz) of rigid_body_tensor_six
      implicit none
      ! Arguments
      real(DP), dimension(6), intent(in) :: v !! Components (xx, yy, zz, xy, xz, yz)
      ! Result
      real(DP), dimension(3,3)           :: t !! Symmetric tensor

      t(1, 1) = v(1)
      t(2, 2) = v(2)
      t(3, 3) = v(3)
      t(1, 2) = v(4)
      t(1, 3) = v(5)
      t(2, 3) = v(6)
      t(2, 1) = v(4)
      t(3, 1) = v(5)
      t(3, 2) = v(6)
   end function rigid_body_tensor_nine


   pure function rigid_body_quat_to_matrix(q) result(a)
      !! author: David A. Minton
      !!
      !! Rotation matrix E(q) of a unit quaternion (Celledoni et al. 2008, Eq. 2.11 and the matrix of Section 2.6).
      implicit none
      real(DP), dimension(4), intent(in) :: q !! Unit quaternion, scalar part first
      real(DP), dimension(3,3)           :: a !! Rotation matrix E(q)

      a(1,1) = 1.0_DP - 2 * (q(3)**2 + q(4)**2)
      a(1,2) = 2 * (q(2) * q(3) - q(1) * q(4))
      a(1,3) = 2 * (q(2) * q(4) + q(1) * q(3))
      a(2,1) = 2 * (q(2) * q(3) + q(1) * q(4))
      a(2,2) = 1.0_DP - 2 * (q(2)**2 + q(4)**2)
      a(2,3) = 2 * (q(3) * q(4) - q(1) * q(2))
      a(3,1) = 2 * (q(2) * q(4) - q(1) * q(3))
      a(3,2) = 2 * (q(3) * q(4) + q(1) * q(2))
      a(3,3) = 1.0_DP - 2 * (q(2)**2 + q(3)**2)
   end function rigid_body_quat_to_matrix


   pure function rigid_body_matrix_to_quat(a) result(q)
      !! author: David A. Minton
      !!
      !! Unit quaternion of a rotation matrix, taking the largest of the four squared components first for accuracy
      !! (Shepperd's method). The sign is chosen so that q0 >= 0 when q0 is the largest component.
      implicit none
      real(DP), dimension(3,3), intent(in) :: a !! Rotation matrix
      real(DP), dimension(4)               :: q !! Unit quaternion of a, scalar part first
      real(DP), dimension(4) :: t
      real(DP) :: s
      integer(I4B) :: i

      t(1) = 1.0_DP + a(1,1) + a(2,2) + a(3,3)
      t(2) = 1.0_DP + a(1,1) - a(2,2) - a(3,3)
      t(3) = 1.0_DP - a(1,1) + a(2,2) - a(3,3)
      t(4) = 1.0_DP - a(1,1) - a(2,2) + a(3,3)
      i = maxloc(t, dim=1)
      s = 2 * sqrt(t(i))
      select case (i)
      case (1)
         q = [s / 4, (a(3,2) - a(2,3)) / s, (a(1,3) - a(3,1)) / s, (a(2,1) - a(1,2)) / s]
      case (2)
         q = [(a(3,2) - a(2,3)) / s, s / 4, (a(1,2) + a(2,1)) / s, (a(1,3) + a(3,1)) / s]
      case (3)
         q = [(a(1,3) - a(3,1)) / s, (a(1,2) + a(2,1)) / s, s / 4, (a(2,3) + a(3,2)) / s]
      case default
         q = [(a(2,1) - a(1,2)) / s, (a(1,3) + a(3,1)) / s, (a(2,3) + a(3,2)) / s, s / 4]
      end select
      q = q / norm2(q)
   end function rigid_body_matrix_to_quat


   pure function rigid_body_frame(mhat, r) result(p)
      !! author: David A. Minton
      !!
      !! The rotation P with rows v, w, mhat, where v = mhat x e_r / |mhat x e_r| and w = mhat x v, so that P mhat = e3.
      implicit none
      real(DP), dimension(3), intent(in) :: mhat !! Unit vector that P maps to e3
      integer(I4B),           intent(in) :: r    !! Reference axis e_r: 1 for e1, any other value for e3
      real(DP), dimension(3,3)           :: p    !! Rotation P with rows v, w, mhat
      real(DP), dimension(3) :: v, w

      select case (r)
      case (1)
         v = [0.0_DP, mhat(3), -mhat(2)]
      case default
         v = [mhat(2), -mhat(1), 0.0_DP]
      end select
      v = v / norm2(v)
      w = [mhat(2) * v(3) - mhat(3) * v(2), mhat(3) * v(1) - mhat(1) * v(3), mhat(1) * v(2) - mhat(2) * v(1)]
      p(1,:) = v
      p(2,:) = w
      p(3,:) = mhat
   end function rigid_body_frame


   pure subroutine rigid_body_free_flow(Ip, q, omega, dt)
      !! author: David A. Minton
      !!
      !! Advance a torque-free rigid body by dt exactly: the attitude quaternion q (body to inertial) and the body-frame
      !! angular velocity omega, for principal moments Ip (any positive values in any order; only their ratios matter).
      implicit none
      real(DP), dimension(3), intent(in)    :: Ip    !! Principal moments of inertia
      real(DP), dimension(4), intent(inout) :: q     !! Attitude quaternion, body to inertial frame
      real(DP), dimension(3), intent(inout) :: omega !! Angular velocity in the body frame
      real(DP),               intent(in)    :: dt    !! Time step
      ! Internals
      real(DP), dimension(3) :: m, mhat, ms, mhs, is, axis
      real(DP), dimension(3,3) :: s, q0, p0, p1, y, qs
      real(DP), dimension(4) :: qa, qb
      integer(I4B), dimension(3) :: idx
      integer(I4B) :: nz, i, jp, j0, j1, r, isym
      real(DP) :: g, tau, i21, i31, i32, del1, del3, d2, del2, kpar, kc, lam, sig, sn0, cn0, phi0, u0, u1, kk
      real(DP) :: sn, cn, dn, phir0, phir1, b13, b31, b21, b23, npar, pic, dpi, psi, iperp, angle

      m(:) = Ip(:) * omega(:)
      g = norm2(m)
      if (g == 0.0_DP) return

      ! Rotation about a principal axis: a fixed rotation about that axis.
      nz = count(m(:) /= 0.0_DP)
      if (nz == 1) then
         i = maxloc(abs(m), dim=1)
         axis(:) = 0.0_DP
         axis(i) = sign(1.0_DP, m(i))
         q = rigid_body_quat_mul(q, rigid_body_axis_quat(axis, abs(omega(i)) * dt))
         q = q / norm2(q)
         return
      end if

      ! Two or three equal moments: steady precession of m about the symmetry axis in the body frame, and a rotation
      ! about the fixed angular momentum at rate G / I_perp. Q(t) = Q(0) Rot(mhat0, G t / I_perp) Rot(e_s, w_s t), with
      ! w_s = m_s (1 / I_s - 1 / I_perp).
      isym = 0
      if (Ip(1) == Ip(2) .and. Ip(2) == Ip(3)) then
         isym = 4
      else if (Ip(1) == Ip(2)) then
         isym = 3
      else if (Ip(2) == Ip(3)) then
         isym = 1
      else if (Ip(1) == Ip(3)) then
         isym = 2
      end if
      if (isym /= 0) then
         mhat(:) = m(:) / g
         if (isym == 4) then
            q = rigid_body_quat_mul(q, rigid_body_axis_quat(mhat, g / Ip(1) * dt))
         else
            iperp = Ip(modulo(isym, 3_I4B) + 1)
            angle = m(isym) * (1.0_DP / Ip(isym) - 1.0_DP / iperp) * dt
            axis(:) = 0.0_DP
            axis(isym) = 1.0_DP
            qa = rigid_body_axis_quat(mhat, g / iperp * dt)
            qb = rigid_body_axis_quat(axis, angle)
            q = rigid_body_quat_mul(rigid_body_quat_mul(q, qa), qb)
            ! m(t) = Rot(e_s, angle)^T m(0)
            p1 = rigid_body_quat_to_matrix(qb)
            ! m^T p1 rather than p1^T m, which gfortran would take to the library matmul
            mhat(:) = m(:)
            m(:) = matmul(mhat, p1)
            omega(:) = m(:) / Ip(:)
         end if
         q = q / norm2(q)
         return
      end if

      ! Three distinct moments. Work in a principal frame with I1 < I2 < I3: ms = S m, with S a signed permutation that is
      ! a proper rotation.
      idx(1) = minloc(Ip, dim=1)
      idx(3) = maxloc(Ip, dim=1)
      idx(2) = 6 - idx(1) - idx(3)
      s(:,:) = 0.0_DP
      do i = 1, 3
         s(i, idx(i)) = 1.0_DP
      end do
      ! The permutation is odd unless idx is a cyclic shift of (1, 2, 3)
      jp = idx(1) * 100 + idx(2) * 10 + idx(3)
      if (jp /= 123 .and. jp /= 231 .and. jp /= 312) s(2,:) = -s(2,:)
      is(:) = Ip(idx(:))
      ms(:) = matmul(s, m)
      mhs(:) = ms(:) / g
      tau = g * dt

      i21 = is(2) - is(1)
      i31 = is(3) - is(1)
      i32 = is(3) - is(2)
      ! The energy differences, free of cancellation: del1 = 1 - 2T I1, del3 = 2T I3 - 1, d2 = 1 - 2T I2 (unit |m|)
      del1 = mhs(2)**2 * i21 / is(2) + mhs(3)**2 * i31 / is(3)
      del3 = mhs(1)**2 * i31 / is(1) + mhs(2)**2 * i32 / is(2)
      d2 = mhs(3)**2 * i32 / is(3) - mhs(1)**2 * i21 / is(1)
      del2 = abs(d2)
      ! On the separatrix itself (measure zero), use a neighbouring orbit with a vanishingly small complementary modulus
      if (del2 == 0.0_DP) del2 = tiny(1.0_DP)**0.25_DP

      b13 = sqrt(is(1) * del3 / i31)
      b31 = sqrt(is(3) * del1 / i31)
      if (d2 <= 0.0_DP) then
         ! m circulates around the axis of the smallest moment (2 T I2 > 1 > 2 T I1): Proposition 2.1 (i), reference axis 3
         r = 3
         b21 = sqrt(is(2) * del1 / i21)
         kc = i31 * del2 / (del3 * i21)
         kpar = 1.0_DP - kc
         sig = sign(1.0_DP, mhs(1))
         lam = sig * sqrt(del3 * i21 / (is(1) * is(2) * is(3)))
         sn0 = mhs(2) / b21
         cn0 = mhs(3) / b31
         npar = -(is(3) * del1) / (is(1) * del3)
      else
         ! m circulates around the axis of the largest moment (2 T I2 < 1 < 2 T I3): Proposition 2.1 (ii), reference axis 1
         r = 1
         b23 = sqrt(is(2) * del3 / i32)
         kc = i31 * del2 / (del1 * i32)
         kpar = 1.0_DP - kc
         sig = sign(1.0_DP, mhs(3))
         lam = sig * sqrt(del1 * i32 / (is(1) * is(2) * is(3)))
         cn0 = mhs(1) / b13
         sn0 = mhs(2) / b23
         npar = -(is(1) * del3) / (is(3) * del1)
      end if

      kk = elliptic_k(kc)
      phi0 = atan2(sn0, cn0)
      j0 = nint(phi0 / PI, kind=I4B)
      u0 = 2 * kk * j0 + elliptic_f_reduced(phi0 - j0 * PI, kpar, kc)
      phir0 = phi0 - j0 * PI
      u1 = u0 + lam * tau
      call elliptic_jacobi(u1, kpar, kc, kk, sn, cn, dn, j1, phir1)

      if (r == 3) then
         mhat = [sig * b13 * dn, b21 * sn, b31 * cn]
      else
         mhat = [b13 * cn, b23 * sn, sig * b31 * dn]
      end if
      mhat(:) = mhat(:) / norm2(mhat)

      ! psi = tau / I_r + c int dtau / (1 - m_r^2), with the integral (1 / (lam B^2)) Delta Pi(am(u), n | k^2)
      pic = 0.0_DP
      if (j1 /= j0) pic = elliptic_pi_complete(npar, kc)
      dpi = 2 * (j1 - j0) * pic + elliptic_pi_reduced(phir1, npar, kpar, kc) - elliptic_pi_reduced(phir0, npar, kpar, kc)
      if (r == 3) then
         psi = tau / is(3) + i31 / (is(1) * is(3) * lam) * dpi
      else
         psi = tau / is(1) - i31 / (is(1) * is(3) * lam) * dpi
      end if
      psi = modulo(psi, TWOPI)

      p0 = rigid_body_frame(mhs, r)
      p1 = rigid_body_frame(mhat, r)
      y(:,:) = 0.0_DP
      y(1,1) = cos(psi); y(1,2) = -sin(psi)
      y(2,1) = sin(psi); y(2,2) = cos(psi)
      y(3,3) = 1.0_DP

      ! Q(t) = Q(0) S^T P0^T Y P1 S
      q0 = rigid_body_quat_to_matrix(q)
      qs = matmul(matmul(matmul(matmul(q0, transpose(s)), transpose(p0)), matmul(y, p1)), s)
      qa = rigid_body_matrix_to_quat(qs)
      if (dot_product(qa, q) < 0.0_DP) qa = -qa
      q = qa
      m(:) = g * matmul(mhat, s)
      omega(:) = m(:) / Ip(:)
   end subroutine rigid_body_free_flow

end module rigid_body
