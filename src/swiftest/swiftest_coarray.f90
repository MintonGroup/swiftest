! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_coarray
   use coarray
contains

   module subroutine swiftest_coarray_balance_system(self, param)
      !! author: David A. Minton
      !!
      !! Checks whether or not the system needs to be rebalance. Rebalancing occurs when the sum of the absolute difference
      !! between !! the number of test particles on each image and the average number distributed across all images is larger than
      !! the number of images.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: img, nimg, navg, ntp, nsum, ndiff
      character(len=NAMELEN) :: ntp_str, nsum_str, ndiff_str, navg_str, nimg_str

      if (.not.param%lcoarray) return
      img = this_image()
      nimg = num_images()
      ntp = self%tp%nbody
      sync all
      if (this_image() == 1 .or. param%log_output) then
         write(param%display_unit, *) "Checking whether test particles need to be rebalanced."
      end if
      nsum = ntp
      ndiff = ntp
      call co_sum(nsum)
      navg = floor(real(nsum) / nimg)
      ndiff = abs(ntp - navg)
      call co_sum(ndiff)

      write(ntp_str, *) ntp
      write(nsum_str, *) nsum
      write(ndiff_str, *) ndiff
      write(navg_str, *) navg
      write(nimg_str, *) nimg

      if (ndiff >= nimg) then
         if (this_image() == 1 .or. param%log_output) then
            write(param%display_unit, *) trim(adjustl(ndiff_str)) // ">=" // trim(adjustl(nimg_str)) // ": Rebalancing"
            flush(param%display_unit)
         end if
         call self%coarray_collect(param)
         call self%coarray_distribute(param)
         sync all
         if (this_image() == 1 .or. param%log_output) then
            write(param%display_unit, *) "Rebalancing complete"
         end if
      else
         if (this_image() == 1 .or. param%log_output) then
            write(param%display_unit, *) trim(adjustl(ndiff_str)) // "<" // trim(adjustl(nimg_str)) // ": No rebalancing needed"
         end if
      end if
      if (this_image() == 1 .or. param%log_output) flush(param%display_unit)
      return
   end subroutine swiftest_coarray_balance_system


   module subroutine swiftest_coarray_coclone_param(param)
      !! author: David A. Minton
      !!
      !! Broadcasts the image 1 parameter to all other images
      implicit none
      ! Arguments
      type(swiftest_parameters), intent(inout) :: param
         !! Collection of parameters


      call co_broadcast(param%integrator, 1)
      call co_broadcast(param%extension, 1)
      call co_broadcast(param%param_file_name, 1)
      call co_broadcast(param%t0, 1)
      call co_broadcast(param%tstart, 1)
      call co_broadcast(param%tstop, 1)
      call co_broadcast(param%dt, 1)
      call co_broadcast(param%iloop, 1)
      call co_broadcast(param%nloops, 1)
      call co_broadcast(param%incbfile, 1)
      call co_broadcast(param%inplfile, 1)
      call co_broadcast(param%intpfile, 1)
      call co_broadcast(param%nc_in, 1)
      call co_broadcast(param%in_type, 1)
      call co_broadcast(param%in_form, 1)
      call co_broadcast(param%istep_out, 1)
      call co_broadcast(param%nstep_out, 1)
      call co_broadcast(param%fstep_out, 1)
      call co_broadcast(param%ltstretch, 1)
      call co_broadcast(param%outfile, 1)
      call co_broadcast(param%out_type, 1)
      call co_broadcast(param%out_form, 1)
      call co_broadcast(param%out_stat, 1)
      call co_broadcast(param%dump_cadence, 1)
      call co_broadcast(param%dump_interval, 1)
      call co_broadcast(param%rmin, 1)
      call co_broadcast(param%rmax, 1)
      call co_broadcast(param%rmaxu, 1)
      call co_broadcast(param%qmin, 1)
      call co_broadcast(param%qmin_coord, 1)
      call co_broadcast(param%lqmin_bary, 1)
      call co_broadcast(param%qmin_alo, 1)
      call co_broadcast(param%qmin_ahi, 1)
      call co_broadcast(param%MU2KG, 1)
      call co_broadcast(param%TU2S, 1)
      call co_broadcast(param%DU2M, 1)
      call co_broadcast(param%MU_name, 1)
      call co_broadcast(param%DU_name, 1)
      call co_broadcast(param%TU_name, 1)
      call co_broadcast(param%GU, 1)
      call co_broadcast(param%inv_c2, 1)
      call co_broadcast(param%GMTINY, 1)
      call co_broadcast(param%min_GMfrag, 1)
      call co_broadcast(param%nfrag_reduction, 1)
      call co_broadcast(param%restitution, 1)
      call co_broadcast(param%bounce_mass_ratio, 1)
      call co_broadcast(param%nfrag_max, 1)
      call co_broadcast(param%nfrag_ref_GM, 1)
      call co_broadcast(param%lmtiny_pl, 1)
      call co_broadcast(param%collision_model, 1)
      call co_broadcast(param%collision_geometry, 1)
      call co_broadcast(param%icollision_geometry, 1)
      call co_broadcast(param%shape_gravity_inner, 1)
      call co_broadcast(param%shape_gravity_outer, 1)
      call co_broadcast(param%encounter_save, 1)
      call co_broadcast(param%lenc_save_trajectory, 1)
      call co_broadcast(param%lenc_save_closest, 1)
      call co_broadcast(param%interaction_loops, 1)
      call co_broadcast(param%encounter_check_plpl, 1)
      call co_broadcast(param%encounter_check_pltp, 1)
      call co_broadcast(param%lflatten_interactions, 1)
      call co_broadcast(param%lencounter_sas_plpl, 1)
      call co_broadcast(param%lencounter_sas_pltp, 1)
      call co_broadcast(param%lrhill_present, 1)
      call co_broadcast(param%lextra_force, 1)
      call co_broadcast(param%lbig_discard, 1)
      call co_broadcast(param%lclose, 1)
      call co_broadcast(param%lclose_plpl, 1)
      call co_broadcast(param%lenergy, 1)
      call co_broadcast(param%lnon_spherical_cb, 1)
      call co_broadcast(param%lrotation, 1)
      call co_broadcast(param%lrigid_rotation, 1)
      call co_broadcast(param%ltides, 1)
      call co_broadcast(param%tide_model, 1)
      call co_broadcast(param%tide_pairs_file, 1)
      call co_broadcast(param%itide_model, 1)
      call co_broadcast(param%E_orbit_orig, 1)
      call co_broadcast(param%GMtot_orig, 1)
      call co_broadcast(param%L_total_orig, 1)
      call co_broadcast(param%L_orbit_orig, 1)
      call co_broadcast(param%L_rot_orig, 1)
      call co_broadcast(param%L_escape, 1)
      call co_broadcast(param%GMescape, 1)
      call co_broadcast(param%E_collisions, 1)
      call co_broadcast(param%E_untracked, 1)
      call co_broadcast(param%lfirstenergy, 1)
      call co_broadcast(param%lfirstkick, 1)
      call co_broadcast(param%lrestart, 1)
      call co_broadcast(param%display_style, 1)
      call co_broadcast(param%display_unit, 1)
      call co_broadcast(param%log_output , 1)
      call co_broadcast(param%lgr, 1)
      call co_broadcast(param%lgr_pseudovel, 1)
      call co_broadcast(param%composition, 1)
      call co_broadcast(param%ias15_epsilon, 1)
      call co_broadcast(param%lfacet_radiation_request, 1)
      call co_broadcast(param%lfacet_radiation, 1)
      call co_broadcast(param%facet_self_interaction, 1)
      call co_broadcast(param%ifacet_self, 1)
      call co_broadcast(param%facet_view_rays, 1)
      call co_broadcast(param%lfacet_mutual_heating, 1)
      call co_broadcast(param%lradiation, 1)
      call co_broadcast(param%radiation_shadow_rmin, 1)
      call co_broadcast(param%lthermal_pl, 1)
      call co_broadcast(param%lyarkovsky, 1)
      call co_broadcast(param%yarkovsky_model, 1)
      call co_broadcast(param%iyarkovsky_model, 1)
      call co_broadcast(param%yarkovsky_rho_cp, 1)
      call co_broadcast(param%yark_rho_cp_sys, 1)
      call co_broadcast(param%yarkovsky_nlayer, 1)
      call co_broadcast(param%lyarkovsky_schach, 1)
      call co_broadcast(param%lradiation_enabled, 1)
      call co_broadcast(param%ltp_physical, 1)
      call co_broadcast(param%ltp_migration, 1)
      call co_broadcast(param%ltp_damping, 1)
      call co_broadcast(param%tp_damping_tau_e, 1)
      call co_broadcast(param%tp_damping_tau_i, 1)
      call co_broadcast(param%tp_damping_nbin, 1)
      call co_broadcast(param%tp_damping_rmin, 1)
      call co_broadcast(param%tp_damping_rmax, 1)
      call co_broadcast(param%tp_damping_plane_steps, 1)
      call co_broadcast(param%lext_pert, 1)
      call co_broadcast(param%ext_pert_dir, 1)
      call co_broadcast(param%ext_pert_integrator, 1)
      call co_broadcast(param%ext_pert_host_id, 1)
      call co_broadcast(param%ext_pert_nsub, 1)
      call coclone(param%ext_pert_direct)
      call co_broadcast(param%ext_pert_interp, 1)
      call co_broadcast(param%lext_pert_linear, 1)
      call co_broadcast(param%lbyorp, 1)
      call co_broadcast(param%lyorp, 1)
      call co_broadcast(param%yorp_file, 1)
      call co_broadcast(param%byorp_file, 1)
      call co_broadcast(param%sigma_sys, 1)
      call co_broadcast(param%yark_radius_threshold_sys, 1)
      call co_broadcast(param%ring_file, 1)
      call co_broadcast(param%lringmoons, 1)
      call co_broadcast(param%lringmoons_conversions, 1)
      call co_broadcast(param%lringmoons_conversions_given, 1)
      call co_broadcast(param%ringmoons_nbins, 1)
      call co_broadcast(param%ringmoons_r_inner, 1)
      call co_broadcast(param%ringmoons_r_outer, 1)
      call co_broadcast(param%ringmoons_particle_radius, 1)
      call co_broadcast(param%ringmoons_particle_density, 1)
      call co_broadcast(param%ringmoons_albedo, 1)
      call co_broadcast(param%ringmoons_emissivity, 1)
      call co_broadcast(param%ringmoons_rot_k, 1)
      call co_broadcast(param%ringmoons_gamma, 1)
      call coclone(param%seed)
      call co_broadcast(param%lcoarray, 1)

      return
   end subroutine swiftest_coarray_coclone_param


   subroutine pack_info_array(info_arr, n, c_buf, r_buf, i_buf)
      !! author: David A. Minton
      !!
      !! Pack an array of swiftest_particle_info into intrinsic integer/real buffers
      !! so Coarray transfers never pass derived types across MPI/OpenCoarrays.
      implicit none
      type(swiftest_particle_info), dimension(:), intent(in) :: info_arr
         !! Particle information objects
      integer(I4B), intent(in) :: n
         !! Number of particle information objects
      integer(I4B), dimension(:), allocatable, intent(out) :: c_buf, i_buf
         !! Character (as character codes) and integer component buffers
      real(DP), dimension(:), allocatable, intent(out) :: r_buf
         !! Real component buffer
      integer(I4B) :: k, j, cbase, rbase, ibase

      allocate(c_buf(4 * NAMELEN * n))
      allocate(r_buf(14 * n))
      allocate(i_buf(4 * n))
      do k = 1, n
         cbase = 4 * NAMELEN * (k - 1)
         do j = 1, NAMELEN
            c_buf(cbase + j)               = iachar(info_arr(k)%name(j:j))
            c_buf(cbase + NAMELEN + j)     = iachar(info_arr(k)%particle_type(j:j))
            c_buf(cbase + 2 * NAMELEN + j) = iachar(info_arr(k)%origin_type(j:j))
            c_buf(cbase + 3 * NAMELEN + j) = iachar(info_arr(k)%status(j:j))
         end do
         rbase = 14 * (k - 1)
         r_buf(rbase + 1)      = info_arr(k)%origin_time
         r_buf(rbase + 2)      = info_arr(k)%discard_time
         r_buf(rbase + 3:rbase + 5)   = info_arr(k)%origin_rh(1:NDIM)
         r_buf(rbase + 6:rbase + 8)   = info_arr(k)%origin_vh(1:NDIM)
         r_buf(rbase + 9:rbase + 11)  = info_arr(k)%discard_rh(1:NDIM)
         r_buf(rbase + 12:rbase + 14) = info_arr(k)%discard_vh(1:NDIM)
         ibase = 4 * (k - 1)
         i_buf(ibase + 1) = info_arr(k)%parent_id
         i_buf(ibase + 2) = info_arr(k)%collision_id
         i_buf(ibase + 3) = info_arr(k)%discard_body_id
         i_buf(ibase + 4) = info_arr(k)%discard_collision_id
      end do
   end subroutine pack_info_array


   subroutine unpack_info_array(c_buf, r_buf, i_buf, n, info_arr)
      !! author: David A. Minton
      !!
      !! Unpack intrinsic integer/real buffers back into an array of swiftest_particle_info.
      implicit none
      integer(I4B), dimension(:), intent(in) :: c_buf, i_buf
         !! Character (as character codes) and integer component buffers
      real(DP), dimension(:), intent(in) :: r_buf
         !! Real component buffer
      integer(I4B), intent(in) :: n
         !! Number of particle information objects
      type(swiftest_particle_info), dimension(:), allocatable, intent(out) :: info_arr
         !! Particle information objects
      integer(I4B) :: k, j, cbase, rbase, ibase

      allocate(info_arr(n))
      do k = 1, n
         cbase = 4 * NAMELEN * (k - 1)
         do j = 1, NAMELEN
            info_arr(k)%name(j:j)          = achar(c_buf(cbase + j))
            info_arr(k)%particle_type(j:j) = achar(c_buf(cbase + NAMELEN + j))
            info_arr(k)%origin_type(j:j)   = achar(c_buf(cbase + 2 * NAMELEN + j))
            info_arr(k)%status(j:j)        = achar(c_buf(cbase + 3 * NAMELEN + j))
         end do
         rbase = 14 * (k - 1)
         info_arr(k)%origin_time        = r_buf(rbase + 1)
         info_arr(k)%discard_time       = r_buf(rbase + 2)
         info_arr(k)%origin_rh(1:NDIM)  = r_buf(rbase + 3:rbase + 5)
         info_arr(k)%origin_vh(1:NDIM)  = r_buf(rbase + 6:rbase + 8)
         info_arr(k)%discard_rh(1:NDIM) = r_buf(rbase + 9:rbase + 11)
         info_arr(k)%discard_vh(1:NDIM) = r_buf(rbase + 12:rbase + 14)
         ibase = 4 * (k - 1)
         info_arr(k)%parent_id            = i_buf(ibase + 1)
         info_arr(k)%collision_id         = i_buf(ibase + 2)
         info_arr(k)%discard_body_id      = i_buf(ibase + 3)
         info_arr(k)%discard_collision_id = i_buf(ibase + 4)
      end do
   end subroutine unpack_info_array


   module subroutine swiftest_coarray_component_clone_info(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts a scalar swiftest_particle_info from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      type(swiftest_particle_info), intent(inout) :: var
         !! Variable to be cloned
      integer(I4B), intent(in), optional :: src_img
         !! Source image to clone from
      ! Internals
      integer(I4B) :: si

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      call co_broadcast(var%name, si)
      call co_broadcast(var%particle_type, si)
      call co_broadcast(var%origin_type, si)
      call co_broadcast(var%status, si)
      call co_broadcast(var%origin_time, si)
      call co_broadcast(var%discard_time, si)
      call co_broadcast(var%origin_rh, si)
      call co_broadcast(var%origin_vh, si)
      call co_broadcast(var%discard_rh, si)
      call co_broadcast(var%discard_vh, si)
      call co_broadcast(var%parent_id, si)
      call co_broadcast(var%collision_id, si)
      call co_broadcast(var%discard_body_id, si)
      call co_broadcast(var%discard_collision_id, si)

      return
   end subroutine swiftest_coarray_component_clone_info


   module subroutine swiftest_coarray_component_clone_info_arr1D(var, src_img)
      !! author: David A. Minton
      !!
      !! Broadcasts a 1D allocatable array of swiftest_particle_info from the specified source image to all images.
      !! The default source image is 1.
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: var
         !! Variable to be cloned
      integer(I4B), intent(in), optional :: src_img
         !! Source image to clone from
      ! Internals
      integer(I4B), dimension(:), allocatable :: c_buf, i_buf
      real(DP), dimension(:), allocatable :: r_buf
      integer(I4B) :: si, n
      logical :: lalloc

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      lalloc = allocated(var)
      if (lalloc) then
         n = size(var)
      else
         n = 0
      end if
      call co_broadcast(lalloc, si)
      call co_broadcast(n, si)

      if (.not. lalloc) then
         if (this_image() /= si .and. allocated(var)) deallocate(var)
         return
      end if

      if (n == 0) then
         if (this_image() /= si) then
            if (allocated(var)) deallocate(var)
            allocate(var(0))
         end if
         return
      end if

      if (this_image() == si) then
         call pack_info_array(var, n, c_buf, r_buf, i_buf)
      else
         allocate(c_buf(4 * NAMELEN * n))
         allocate(r_buf(14 * n))
         allocate(i_buf(4 * n))
      end if
      call co_broadcast(c_buf, si)
      call co_broadcast(r_buf, si)
      call co_broadcast(i_buf, si)

      if (this_image() /= si) then
         if (allocated(var)) deallocate(var)
         call unpack_info_array(c_buf, r_buf, i_buf, n, var)
      end if

      deallocate(c_buf, r_buf, i_buf)

      return
   end subroutine swiftest_coarray_component_clone_info_arr1D


   module subroutine swiftest_coarray_component_scatter_info_arr1D(var, counts, src_img)
      !! author: David A. Minton
      !!
      !! Scatters a 1D allocatable array of swiftest_particle_info from the source image (default 1), so that each image
      !! keeps only its own block of bodies (see coscatter in the coarray module).
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: var
         !! Variable to be scattered; on exit, each image holds only its own block of the source image's array
      integer(I4B), dimension(:), intent(in) :: counts
         !! Number of bodies that go to each image (the same on all images)
      integer(I4B), intent(in), optional :: src_img
         !! Source image to scatter from (default 1)
      ! Internals
      integer(I4B), dimension(:), allocatable :: c_buf, i_buf
      real(DP), dimension(:), allocatable :: r_buf
      integer(I4B) :: si, ntot, mode

      if (present(src_img)) then
         si = src_img
      else
         si = 1
      end if

      ! mode 0: not allocated; mode 1: not a per-body array, so broadcast it whole; mode 2: scatter
      ntot = sum(counts)
      if (this_image() == si) then
         if (.not. allocated(var)) then
            mode = 0
         else if (size(var) < ntot) then
            mode = 1
         else
            mode = 2
         end if
      end if
      call co_broadcast(mode, si)

      select case(mode)
      case(0)
         if (allocated(var)) deallocate(var)
         return
      case(1)
         call coclone(var, si)
         return
      end select

      if (this_image() == si) then
         call pack_info_array(var, ntot, c_buf, r_buf, i_buf)
      else
         allocate(c_buf(0), r_buf(0), i_buf(0))
      end if
      call coscatter(c_buf, counts, si, width=4 * NAMELEN)
      call coscatter(r_buf, counts, si, width=14)
      call coscatter(i_buf, counts, si, width=4)

      if (allocated(var)) deallocate(var)
      call unpack_info_array(c_buf, r_buf, i_buf, counts(this_image()), var)
      deallocate(c_buf, r_buf, i_buf)

      return
   end subroutine swiftest_coarray_component_scatter_info_arr1D


   module subroutine swiftest_coarray_component_collect_info_arr1D(var, dest_img)
      !! author: David A. Minton
      !!
      !! Collects a 1D allocatable array of swiftest_particle_info from all images into destination image.
      !! The default destination image is 1.
      implicit none
      ! Arguments
      type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: var
         !! Variable to be collected
      integer(I4B), intent(in), optional :: dest_img
         !! Destination image to collect to
      ! Internals
      integer(I4B), dimension(:), allocatable :: counts, c_buf, i_buf
      real(DP), dimension(:), allocatable :: r_buf
      integer(I4B) :: di, nimg, ntot

      if (present(dest_img)) then
         di = dest_img
      else
         di = 1
      end if

      allocate(counts(num_images()))
      counts = 0
      if (allocated(var)) then
         counts(this_image()) = size(var)
      else
         counts(this_image()) = -1
      end if
      call co_sum(counts)

      if (all(counts < 0)) return

      ntot = sum(counts, mask=(counts > 0))
      if (ntot == 0) then
         if (this_image() == di) then
            if (.not. allocated(var)) allocate(var(0))
         else
            if (allocated(var)) deallocate(var)
         end if
         return
      end if

      nimg = counts(this_image())
      if (nimg > 0) then
         call pack_info_array(var, nimg, c_buf, r_buf, i_buf)
      else
         allocate(c_buf(0), r_buf(0), i_buf(0))
      end if

      call cocollect(c_buf, di)
      call cocollect(r_buf, di)
      call cocollect(i_buf, di)

      if (this_image() == di) then
         if (allocated(var)) deallocate(var)
         call unpack_info_array(c_buf, r_buf, i_buf, ntot, var)
      else
         if (allocated(var)) deallocate(var)
      end if

      return
   end subroutine swiftest_coarray_component_collect_info_arr1D


   module subroutine swiftest_coarray_collect_system(self, param)
      !! author: David A. Minton
      !!
      !! Collects all the test particles from other images into the image #1 test particle system. The specific procedures
      !! are called, not the generic cocollect of each module: ifx 2024.1 stops with an internal compiler error when it
      !! merges the three generics
      use whm, only: whm_tp, whm_coarray_cocollect_tp
      use helio, only: helio_tp, helio_coarray_cocollect_tp
      use rmvs, only: rmvs_tp, rmvs_coarray_cocollect_tp
      use symba, only: symba_tp, symba_coarray_cocollect_tp
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      character(len=NAMELEN) :: image_num_char

      if (.not.param%lcoarray) return

      if (this_image() == 1 .or. param%log_output) then
         write(image_num_char, *) num_images()
         write(param%display_unit, *) " Collecting test particles from " // trim(adjustl(image_num_char)) // " images."
         if (param%log_output) flush(param%display_unit)
      end if

      select type(tp => self%tp)
      type is (symba_tp)
         call symba_coarray_cocollect_tp(tp)
      type is (rmvs_tp)
         call rmvs_coarray_cocollect_tp(tp)
      type is (helio_tp)
         call helio_coarray_cocollect_tp(tp)
      type is (whm_tp)
         call whm_coarray_cocollect_tp(tp)
      end select

      return
   end subroutine swiftest_coarray_collect_system


   subroutine swiftest_coarray_scatter_tp(tp, counts)
      !! author: David A. Minton
      !!
      !! Scatters the per-particle components of a test particle object from image 1, so that image i keeps only its own
      !! counts(i) particles. The scalar components are broadcast.
      implicit none
      ! Arguments
      class(swiftest_tp), intent(inout) :: tp
         !! Swiftest test particle object
      integer(I4B), dimension(:), intent(in) :: counts
         !! Number of particles that go to each image (the same on all images)

      call co_broadcast(tp%lfirst, 1)
      call coscatter(tp%id, counts)
      call coscatter(tp%info, counts)
      call coscatter(tp%lmask, counts)
      call coscatter(tp%status, counts)
      call coscatter(tp%ldiscard, counts)
      call coscatter(tp%lcollision, counts)
      call coscatter(tp%lencounter, counts)
      call coscatter(tp%mu, counts)
      call coscatter(tp%rh, counts)
      call coscatter(tp%vh, counts)
      call coscatter(tp%rb, counts)
      call coscatter(tp%vb, counts)
      call coscatter(tp%ah, counts)
      call coscatter(tp%aobl, counts)
      call coscatter(tp%agr, counts)
      call coscatter(tp%ir3h, counts)
      call coscatter(tp%isperi, counts)
      call coscatter(tp%peri, counts)
      call coscatter(tp%atp, counts)
      call coscatter(tp%a, counts)
      call coscatter(tp%e, counts)
      call coscatter(tp%inc, counts)
      call coscatter(tp%capom, counts)
      call coscatter(tp%omega, counts)
      call coscatter(tp%capm, counts)
      call coscatter(tp%radius, counts)
      call coscatter(tp%density, counts)
      call coscatter(tp%albedo, counts)
      call coscatter(tp%emissivity, counts)
      call coscatter(tp%rot_k, counts)
      call coscatter(tp%gamma, counts)
      call coscatter(tp%heat_capacity, counts)
      call coscatter(tp%rot, counts)
      call coscatter(tp%thermal, counts)
      call coscatter(tp%tau_a, counts)
      call coscatter(tp%nplenc, counts)
      tp%nbody = counts(this_image())

      return
   end subroutine swiftest_coarray_scatter_tp


   module subroutine swiftest_coarray_distribute_system(self, param)
      !! author: David A. Minton
      !!
      !! Distributes test particles from image #1 out to all images. Each image receives only its own block of particles.
      use whm, only: whm_tp
      use helio, only: helio_tp
      use rmvs, only: rmvs_tp
      use symba, only: symba_tp
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: ntot, nremaining
      integer(I4B), dimension(:), allocatable :: counts
      character(len=NAMELEN) :: image_num_char, ntp_num_char

      if (.not.param%lcoarray) return
      associate(nbody_system => self)

         ntot = nbody_system%tp%nbody
         call co_broadcast(ntot, 1)
         if (ntot == 0) return

         write(image_num_char, *) num_images()

         if (this_image() == 1 .or. param%log_output) then
            write(ntp_num_char, *) ntot
            write(param%display_unit, *) " Distributing " // trim(adjustl(ntp_num_char)) // " test particles across " // &
                                                            trim(adjustl(image_num_char)) // " images."
            if (param%log_output) flush(param%display_unit)
         end if

         ! Image i gets the next counts(i) particles, as evenly as possible. Each image receives only its own block.
         allocate(counts(num_images()))
         counts(:) = ntot / num_images()
         nremaining = mod(ntot, num_images())
         counts(1:nremaining) = counts(1:nremaining) + 1

         select type(tp => nbody_system%tp)
         type is (symba_tp)
            call coscatter(tp%levelg, counts)
            call coscatter(tp%levelm, counts)
            if (allocated(tp%ltaken)) deallocate(tp%ltaken)
            call swiftest_coarray_scatter_tp(tp, counts)
         type is (rmvs_tp)
            call coscatter(tp%lperi, counts)
            call coscatter(tp%plperP, counts)
            call coscatter(tp%plencP, counts)
            call co_broadcast(tp%index, 1)
            call co_broadcast(tp%ipleP, 1)
            call co_broadcast(tp%lplanetocentric, 1)
            call swiftest_coarray_scatter_tp(tp, counts)
         type is (helio_tp)
            call swiftest_coarray_scatter_tp(tp, counts)
         type is (whm_tp)
            call swiftest_coarray_scatter_tp(tp, counts)
         end select

         if (param%log_output) then
            write(image_num_char, *) this_image()
            write(ntp_num_char, *) nbody_system%tp%nbody
            write(param%display_unit, *) "Image " // trim(adjustl(image_num_char)) // " ntp: " // trim(adjustl(ntp_num_char))
            flush(param%display_unit)
         end if

         deallocate(counts)
         if (param%log_output) flush(param%display_unit)
         sync all
      end associate

      return
   end subroutine swiftest_coarray_distribute_system


end submodule s_swiftest_coarray
