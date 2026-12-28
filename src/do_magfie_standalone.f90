module do_magfie_mod
    use iso_fortran_env, only: dp => real64
    use util
    use spline

    implicit none

    real(dp), private :: s_prev = -1.0_dp
    real(dp), private, allocatable :: spl_val_c(:, :), spl_val_s(:, :)
    ! Work arrays previously automatic on stack (size=nmode)
    real(dp), private, allocatable :: B0mnc(:), dB0dsmnc(:), B0mns(:), dB0dsmns(:)
    real(dp), private, allocatable :: costerm(:), sinterm(:)
    ! bfac carried by B0mnc etc.; flux-function spline values at profile_x1
    real(dp), private :: amplitude_bfac = 0.0_dp, profile_x1 = -1.0_dp
    real(dp), private :: profile_spl(3, 3) = 0.0_dp

    real(dp), parameter :: sign_theta = -1.0_dp  ! negative for left-handed

    real(dp) :: s = 0.0_dp, psi_pr = 0.0_dp, Bthcov = 0.0_dp, Bphcov = 0.0_dp, &
                dBthcovds = 0.0_dp, dBphcovds = 0.0_dp, &
                q = 0.0_dp, dqds = 0.0_dp, iota = 0.0_dp, R0 = 0.0_dp, a = 0.0_dp, &
                eps = 0.0_dp, B0h = 0.0_dp, B00 = 0.0_dp
    real(dp) :: bfac = 1.0_dp
    ! B0h is the 0th theta harmonic of bmod on current flux surface
    ! and B00 the 0th theta harmonic of bmod on the innermost flux surface

    real(dp), allocatable, protected :: params0(:, :), modes0(:, :, :)
    integer, protected :: m0b, n0b, nflux, nfp, nmode

    real(dp), allocatable, protected :: spl_coeff1(:, :, :), spl_coeff2(:, :, :, :)
    ! Work arrays for booz_to_cyl (size=nmode)
    real(dp), private, allocatable :: rmnc(:), rmns(:), zmnc(:), zmns(:)

    real(dp), parameter :: current_to_covar = 2.0e-1_dp
    real(dp) :: ItoB = current_to_covar * sign_theta ! Covariant B (cgs) from I (SI)
    ! Bcov=mu0/2pi*I,mu0->4pi/c,I->10^(-1)*c*I

    integer :: ncol1 = 0, ncol2 = 0 ! number of columns in input file

    integer :: inp_swi = 0 ! type of input file

    ! Shared, unscaled volume derivatives; checked at load and at radial use.
    real(dp), private, allocatable :: bc_dvds(:)
    character(len=:), private, allocatable :: bc_filename
    real(dp), private, parameter :: bc_volume_tolerance = 5.0e-2_dp

    ! The toroidal component of curl h needs the covariant radial component B_s of
    ! the field, which do_magfie does not compute from the geometry of the file.
    ! The radial and poloidal components are exact; a consumer of hcurl(2) must
    ! check this first.
    logical, parameter :: hcurl_toroidal_is_available = .false.

    ! Initialization flag for threadprivate allocatable arrays
    logical, save :: magfie_arrays_initialized = .false.

    ! Magic sentinel for auto-initializing threadprivate state in worker threads
    ! DATA/initializers don't run in worker threads, so we use a magic value
    integer, parameter :: MAGFIE_INIT_SENTINEL = 314159265
    integer, save :: magfie_thread_init_state = 0

    ! Working buffers (per-thread cache and temporary arrays)
    !$omp threadprivate (magfie_arrays_initialized, magfie_thread_init_state)
    !$omp threadprivate (s_prev, spl_val_c, spl_val_s)
    !$omp threadprivate (B0mnc, dB0dsmnc, B0mns, dB0dsmns, costerm, sinterm)
    !$omp threadprivate (rmnc, rmns, zmnc, zmns)
    !$omp threadprivate (amplitude_bfac, profile_x1, profile_spl)

    ! Flux-surface dependent quantities (computed per-thread for each s)
    !$omp threadprivate (s, Bthcov, Bphcov, dBthcovds, dBphcovds)
    !$omp threadprivate (q, dqds, iota, eps, B0h)

    ! Shared data (NOT threadprivate): bfac, params0, modes0, m0b, n0b, nflux,
    ! nfp, nmode, spl_coeff1, spl_coeff2, ncol1, ncol2, inp_swi, a, B00, psi_pr,
    ! R0, ItoB

    ! inp_swi == 10: Boozer chartmap (NetCDF) input via libneo reader.
    ! Shared read-only arrays; populated once by read_boozer_chartmap_file.
    integer :: cm_n_rho = 0, cm_n_theta = 0
    real(dp) :: cm_torflux = 0.0_dp, cm_h_theta = 0.0_dp
    real(dp) :: cm_rho_min = 0.0_dp, cm_rho_max = 0.0_dp
    real(dp), allocatable, protected :: cm_rho(:)
    real(dp), allocatable, protected :: cm_s_aphi(:)        ! s abscissa for A_phi
    real(dp), allocatable, protected :: cm_spl_aphi(:, :)   ! spline of A_phi(s)
    real(dp), allocatable, protected :: cm_spl_Bth(:, :)    ! spline of B_theta(rho)
    real(dp), allocatable, protected :: cm_spl_Bph(:, :)    ! spline of B_phi(rho)
    ! Bmod(rho, theta) as a theta Fourier series (trigonometric interpolant of
    ! the endpoint-excluded theta grid), each harmonic splined in rho:
    ! (n_rho-1, 5, 0:cm_m_max) for the cosine and sine amplitudes.
    integer :: cm_m_max = 0
    real(dp), allocatable, protected :: cm_spl_bmod_c(:, :, :)
    real(dp), allocatable, protected :: cm_spl_bmod_s(:, :, :)

contains

    subroutine set_s(s_)
        real(dp), intent(in) :: s_

        s = s_
    end subroutine set_s

    subroutine magfie_thread_init()
        ! Initialize threadprivate variables for this thread
        ! Must be called once per thread before using magfie routines
        magfie_arrays_initialized = .false.
        s_prev = -1.0_dp
        profile_x1 = -1.0_dp
    end subroutine magfie_thread_init

    subroutine read_boozer_file(path)
        ! Main thread only: Read Boozer file and prepare shared spline data
        ! This should be called ONCE before parallel region
        character(len=*), intent(in) :: path
        integer :: j, k

        if (inp_swi == 10) then
            call read_boozer_chartmap_file(path)
            return
        end if

        ncol1 = 5
        if (inp_swi == 8) ncol2 = 4 ! tok_circ
        if (inp_swi == 9) ncol2 = 8 ! ASDEX

        ! allocates params0, modes0 - SHARED arrays
        call boozer_read(path)

        ! Allocate SHARED spline coefficient arrays
        if (allocated(spl_coeff1)) then
            if (size(spl_coeff1, 1) /= nflux - 1) deallocate(spl_coeff1, spl_coeff2)
        end if
        if (.not. allocated(spl_coeff1)) then
            allocate (spl_coeff1(nflux - 1, 5, ncol1))
            allocate (spl_coeff2(nflux - 1, 5, ncol2, nmode))
        end if

        do k = 1, ncol1
            spl_coeff1(:, :, k) = spline_coeff(params0(:, 1), params0(:, k + 1))
        end do

        do j = 1, nmode
            do k = 1, ncol2
                spl_coeff2(:, :, k, j) = spline_coeff(params0(:, 1), modes0(:, j, k + 2))
            end do
        end do

        ! Set B00 from first mode
        B00 = 1.0e4_dp * modes0(1, 1, 6) * bfac
        profile_x1 = -1.0_dp
    end subroutine read_boozer_file

    logical function s_outside_data(s_)
        ! True if s_ lies outside the radial range tabulated in the Boozer file.
        ! do_magfie clamps to this range instead of extrapolating, so such a
        ! flux surface would silently carry the field of the nearest data surface.
        real(dp), intent(in) :: s_
        real(dp), parameter :: rel_tol = 1.0e-12_dp

        s_outside_data = .false.
        if (inp_swi == 10) return
        if (.not. allocated(params0)) return
        if (s_ < params0(1, 1)*(1.0_dp - rel_tol)) then
            s_outside_data = .true.
        else if (s_ > params0(nflux, 1)*(1.0_dp + rel_tol)) then
            s_outside_data = .true.
        end if
    end function s_outside_data

    subroutine init_magfie_at_s()
        ! Per-thread: Initialize magnetic field at current s value
        ! Assumes s is already set via set_s()
        ! Allocates threadprivate working buffers and computes s-dependent values
        real(dp) :: x(3), bmod, sqrtg
        real(dp), dimension(3) :: bder, hcovar, hctrvr, hcurl

        ! Auto-initialize threadprivate state if not yet done for this thread
        ! (DATA/initializers don't run in worker threads)
        if (magfie_thread_init_state /= MAGFIE_INIT_SENTINEL) then
            call magfie_thread_init()
            magfie_thread_init_state = MAGFIE_INIT_SENTINEL
        end if

        ! Allocate threadprivate working buffers (safe for undefined allocation status)
        if (.not. magfie_arrays_initialized) then
            if (inp_swi /= 10) then
                if (allocated(B0mnc)) deallocate(B0mnc)
                if (allocated(dB0dsmnc)) deallocate(dB0dsmnc)
                allocate(B0mnc(nmode), dB0dsmnc(nmode))
                if (ncol2 >= 8) then
                    if (allocated(B0mns)) deallocate(B0mns)
                    if (allocated(dB0dsmns)) deallocate(dB0dsmns)
                    allocate(B0mns(nmode), dB0dsmns(nmode))
                end if
                if (allocated(costerm)) deallocate(costerm)
                if (allocated(sinterm)) deallocate(sinterm)
                allocate(costerm(nmode), sinterm(nmode))

                if (allocated(rmnc)) deallocate(rmnc)
                if (allocated(rmns)) deallocate(rmns)
                if (allocated(zmnc)) deallocate(zmnc)
                if (allocated(zmns)) deallocate(zmns)
                allocate(rmnc(nmode), rmns(nmode), zmnc(nmode), zmns(nmode))

                if (allocated(spl_val_c)) deallocate(spl_val_c)
                if (allocated(spl_val_s)) deallocate(spl_val_s)
                allocate(spl_val_c(3, nmode), spl_val_s(3, nmode))
            end if

            magfie_arrays_initialized = .true.
        end if

        if (s_outside_data(s)) then
            write (0, '(A,ES12.5,A,ES12.5,A,ES12.5,A)') &
                "init_magfie_at_s: s = ", s, " is outside the Boozer file range [", &
                params0(1, 1), ",", params0(nflux, 1), "]; refusing to clamp"
            error stop "s outside Boozer file radial range"
        end if

        ! Initialize cache
        s_prev = -1.0_dp
        profile_x1 = -1.0_dp

        x(1) = s
        x(2) = 0.0
        x(3) = 0.0
        call do_magfie(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
    end subroutine init_magfie_at_s

    subroutine rotational_transform(s_in, s_used, iota_)
        ! iota of the axisymmetric field at s_in, without touching the surface
        ! state. s_used is s_in limited to the tabulated range, as in do_magfie.
        real(dp), intent(in) :: s_in
        real(dp), intent(out) :: s_used, iota_

        real(dp) :: spl_val(3)

        if (inp_swi == 10) then
            s_used = min(cm_s_aphi(size(cm_s_aphi)), max(cm_s_aphi(1), s_in))
            spl_val = spline_val_0(cm_spl_aphi, s_used)
            iota_ = -spl_val(2) / cm_torflux
        else
            s_used = min(params0(nflux, 1), max(params0(1, 1), s_in))
            spl_val = spline_val_0(spl_coeff1(:, :, 1), s_used)
            iota_ = spl_val(1)
        end if
    end subroutine rotational_transform

    subroutine do_magfie_init(path)
        ! init axisymmetric part of field from infile
        ! Backward compatibility wrapper: calls read_boozer_file + init_magfie_at_s
        character(len=*), intent(in) :: path

        if (inp_swi == 10) then
            call read_boozer_chartmap_file(path)
        else
            call read_boozer_file(path)
        end if
        call init_magfie_at_s()
    end subroutine do_magfie_init

    subroutine do_magfie(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        ! Evaluate unperturbed axisymmetric magnetic field in point x = (s, ph, th)
        real(dp), dimension(:), intent(in) :: x
        real(dp), intent(out) :: bmod
        real(dp), intent(out) :: sqrtg
        real(dp), dimension(size(x)), intent(out) :: bder
        real(dp), dimension(size(x)), intent(out) :: hcovar
        real(dp), dimension(size(x)), intent(out) :: hctrvr
        real(dp), dimension(size(x)), intent(out) :: hcurl

        real(dp) :: spl_val(3)
        real(dp) :: sqgbmod, sqgbmod2  ! sqg*B, sqg*B^2
        real(dp) :: x1

        if (inp_swi == 10) then
            call do_magfie_chartmap(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
            return
        end if

        ! safety measure in order not to extrapolate
        ! note: this is s
        x1 = max(params0(1, 1), x(1))
        x1 = min(params0(nflux, 1), x1)

        ! Orbit integrals call this at fixed s for every theta: the flux
        ! function splines are evaluated again only when s changes.
        if (x1 /= profile_x1) then
            call check_bc_volume_support(x1)
            ! Return into the local vector before storing in the threadprivate cache.
            spl_val = spline_val_0(spl_coeff1(:, :, 3), x1)
            profile_spl(:, 3) = spl_val
            spl_val = spline_val_0(spl_coeff1(:, :, 2), x1)
            profile_spl(:, 2) = spl_val
            spl_val = spline_val_0(spl_coeff1(:, :, 1), x1)
            profile_spl(:, 1) = spl_val
            profile_x1 = x1
        end if
        Bthcov = ItoB * profile_spl(1, 3) * bfac
        dBthcovds = ItoB * profile_spl(2, 3) * bfac
        Bphcov = ItoB * profile_spl(1, 2) * bfac
        dBphcovds = ItoB * profile_spl(2, 2) * bfac
        iota = profile_spl(1, 1)
        q = 1 / iota
        dqds = -profile_spl(2, 1) / iota**2

        ! calculate B-field from modes; the scaled amplitudes are refreshed
        ! only when cached_spline would refresh them (or bfac changes).
        if (abs(x1 - s_prev) >= spline_cache_tol .or. bfac /= amplitude_bfac) then
            if (inp_swi == 8) then
                call cached_spline(x1, s_prev, spl_coeff2(:, :, 4, :), spl_val_c)
                B0mnc(:) = 1.0e4_dp * spl_val_c(1, :) * bfac
                dB0dsmnc(:) = 1.0e4_dp * spl_val_c(2, :) * bfac
            else if (inp_swi == 9) then
                call cached_spline(x1, s_prev, spl_coeff2(:, :, 7, :), spl_val_c)
                B0mnc(:) = 1.0e4_dp * spl_val_c(1, :) * bfac
                dB0dsmnc(:) = 1.0e4_dp * spl_val_c(2, :) * bfac
                call cached_spline(x1, s_prev, spl_coeff2(:, :, 8, :), spl_val_s)
                B0mns(:) = 1.0e4_dp * spl_val_s(1, :) * bfac
                dB0dsmns(:) = 1.0e4_dp * spl_val_s(2, :) * bfac
            end if
            amplitude_bfac = bfac
        end if
        B0h = B0mnc(1)

        ! Keep the forward phase recurrence: changing the equilibrium rounding
        ! perturbs bounce trajectories and the nested adaptive Krook quadrature.
        call fast_sin_cos(modes0(1, :, 1), x(3), sinterm, costerm)
        if (inp_swi == 8) then
            bmod = sum(B0mnc * costerm)
            bder(1) = sum(dB0dsmnc * costerm) / bmod
            bder(2) = 0.0_dp
            bder(3) = sum(-modes0(1, :, 1) * B0mnc * sinterm) / bmod
        else if (inp_swi == 9) then
            bmod = sum(B0mnc * costerm + B0mns * sinterm)
            bder(1) = sum(dB0dsmnc * costerm + dB0dsmns * sinterm) / bmod
            bder(2) = 0.0_dp
            bder(3) = sum(-modes0(1, :, 1) * B0mnc * sinterm &
                          + modes0(1, :, 1) * B0mns * costerm) / bmod
        end if

        sqgbmod2 = sign_theta * psi_pr * (Bphcov + iota * Bthcov)
        sqgbmod = sqgbmod2 / bmod
        sqrtg = sqgbmod / bmod

        ! hcovar(1) = B_s/|B| is not computed here, and the zero is an
        ! approximation rather than an identity. For an axisymmetric field it is
        ! determined by geometry the .bc does store, via
        !
        !   B_s = (psi'/R) * (R_s*R_th + Z_s*Z_th)/J_pol
        !         + F * (2*pi/nper) * dv/ds
        !
        ! with J_pol = R_s*Z_th - R_th*Z_s the poloidal Jacobian and F the
        ! toroidal field function. Computing it needs the s-derivatives of the
        ! R, Z and v harmonics, which this module currently splines only for B,
        ! and it inherits the sign convention of the stored shift v. That
        ! convention is the one under audit for the ITER TC24 canonical file, so
        ! implementing this before it is settled would bake the disputed choice
        ! into a field component. Left explicit rather than silently zero.
        hcovar(1) = 0.0_dp
        hcovar(2) = Bphcov / bmod
        hcovar(3) = Bthcov / bmod

        hctrvr(1) = 0.0_dp
        hctrvr(2) = sign_theta * psi_pr / sqgbmod
        hctrvr(3) = sign_theta * iota * psi_pr / sqgbmod

        call axisymmetric_hcurl(bmod, sqrtg, bder, hcovar, hcurl)

        s_prev = x1

    end subroutine do_magfie

    subroutine do_magfie_chartmap(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
        ! Evaluate field from Boozer chartmap data (inp_swi == 10).
        ! x = (s, phi, theta); Boozer convention theta is the poloidal angle.
        real(dp), dimension(:), intent(in) :: x
        real(dp), intent(out) :: bmod
        real(dp), intent(out) :: sqrtg
        real(dp), dimension(size(x)), intent(out) :: bder
        real(dp), dimension(size(x)), intent(out) :: hcovar
        real(dp), dimension(size(x)), intent(out) :: hctrvr
        real(dp), dimension(size(x)), intent(out) :: hcurl

        real(dp) :: spl_val(3), rho1, s1, dAphi_ds
        real(dp) :: dBmod_drho, dBmod_dth, cos_m, sin_m
        real(dp) :: spl_c(3), spl_s(3)
        real(dp) :: sqgbmod, sqgbmod2
        integer :: m

        s1 = max(cm_s_aphi(1), x(1))
        s1 = min(cm_s_aphi(size(cm_s_aphi)), s1)
        rho1 = max(cm_rho_min, sqrt(s1))
        rho1 = min(cm_rho_max, rho1)

        ! Radial profiles from chartmap splines.
        spl_val = spline_val_0(cm_spl_aphi, s1)
        dAphi_ds = spl_val(2)
        ! iota = -dA_phi/ds / torflux  (A_phi = -torflux * integral iota ds)
        iota = -dAphi_ds / cm_torflux
        q = 1.0_dp / iota
        dqds = spl_val(3) / (cm_torflux * iota**2)

        ! Chartmap stores B_theta/B_phi in G*cm with the sign from buco/bvco (no
        ! sign_theta flip).  The .bc path applies ItoB = sign_theta * mu0/(2*pi)*1e6
        ! which introduces an extra sign_theta factor.  Apply it here so that Bthcov
        ! and Bphcov carry the same sign convention as the .bc path.
        spl_val = spline_val_0(cm_spl_Bth, rho1)
        Bthcov = sign_theta * spl_val(1) * bfac
        ! chain rule: dBthcov/ds = dBthcov/drho * drho/ds, drho/ds = 1/(2*rho)
        dBthcovds = sign_theta * spl_val(2) * bfac / (2.0_dp * rho1)

        spl_val = spline_val_0(cm_spl_Bph, rho1)
        Bphcov = sign_theta * spl_val(1) * bfac
        dBphcovds = sign_theta * spl_val(2) * bfac / (2.0_dp * rho1)

        ! psi_pr matches the .bc path: .bc stores flux < 0 for this orientation so
        ! psi_pr = flux*1e8/(2*pi) < 0, while torflux in the chartmap = |psi_pr|.
        ! Set psi_pr = -cm_torflux so sign_theta*psi_pr has the same sign in both paths.
        psi_pr = -cm_torflux * bfac

        ! Bmod from its theta Fourier series. Unlike linear interpolation on the
        ! theta grid, this gives a continuous dBmod/dtheta that matches the .bc
        ! path; a piecewise-constant derivative biases the bounce integrals.
        bmod = 0.0_dp
        dBmod_drho = 0.0_dp
        dBmod_dth = 0.0_dp
        do m = 0, cm_m_max
            spl_c = spline_val_0(cm_spl_bmod_c(:, :, m), rho1)
            spl_s = spline_val_0(cm_spl_bmod_s(:, :, m), rho1)
            cos_m = cos(real(m, dp) * x(3))
            sin_m = sin(real(m, dp) * x(3))
            bmod = bmod + spl_c(1) * cos_m + spl_s(1) * sin_m
            dBmod_drho = dBmod_drho + spl_c(2) * cos_m + spl_s(2) * sin_m
            dBmod_dth = dBmod_dth + real(m, dp) * (spl_s(1) * cos_m - spl_c(1) * sin_m)
        end do
        bmod = bmod * bfac
        dBmod_drho = dBmod_drho * bfac
        dBmod_dth = dBmod_dth * bfac
        B0h = bmod

        ! dBmod/ds via chain rule through rho.
        bder(1) = dBmod_drho / (2.0_dp * rho1 * bmod)
        ! x(2) is the toroidal angle phi; Bmod has no phi dependence in axisymmetric
        ! (nfp=1, phi=0 slice) Boozer coordinates, so bder(2)=0 is exact.
        bder(2) = 0.0_dp
        bder(3) = dBmod_dth / bmod

        sqgbmod2 = sign_theta * psi_pr * (Bphcov + iota * Bthcov)
        sqgbmod = sqgbmod2 / bmod
        sqrtg = sqgbmod / bmod

        hcovar(1) = 0.0_dp
        hcovar(2) = Bphcov / bmod
        hcovar(3) = Bthcov / bmod

        hctrvr(1) = 0.0_dp
        hctrvr(2) = sign_theta * psi_pr / sqgbmod
        hctrvr(3) = sign_theta * iota * psi_pr / sqgbmod

        call axisymmetric_hcurl(bmod, sqrtg, bder, hcovar, hcurl)

    end subroutine do_magfie_chartmap

    subroutine read_boozer_chartmap_file(path)
        ! Read a Boozer chartmap NetCDF file via libneo's boozer_chartmap_io reader
        ! and build the shared spline arrays for do_magfie_chartmap.
        use boozer_chartmap_io, only: read_boozer_chartmap
        use boozer_chartmap_types, only: boozer_chartmap_data_t

        character(len=*), intent(in) :: path

        type(boozer_chartmap_data_t) :: d
        integer :: j, m, n_s_aphi
        real(dp) :: theta_j
        real(dp), allocatable :: bmod_c(:), bmod_s(:)

        call read_boozer_chartmap(path, d)

        cm_n_rho = d%n_rho
        ! The libneo reader appends the periodic theta = 2*pi node to the file
        ! grid; keep only the distinct nodes for the Fourier transform below.
        cm_n_theta = d%n_theta - 1
        cm_torflux = d%torflux
        cm_h_theta = d%h_theta
        cm_rho_min = d%rho(1)
        cm_rho_max = d%rho(d%n_rho)
        n_s_aphi = d%n_s
        R0 = d%rmajor * 100.0_dp  ! m -> cm
        a = d%aminor * 100.0_dp  ! m -> cm
        if (a <= 0.0_dp) then
            error stop "Boozer chartmap has no usable minor radius"
        end if
        ! psi_pr stored globally; negate torflux to match the .bc sign convention
        ! (chartmap torflux > 0, .bc psi_pr = flux*1e8/(2*pi) < 0 for typical orientation).
        psi_pr = -d%torflux * bfac

        if (allocated(cm_rho)) deallocate(cm_rho)
        if (allocated(cm_s_aphi)) deallocate(cm_s_aphi)
        if (allocated(cm_spl_aphi)) deallocate(cm_spl_aphi)
        if (allocated(cm_spl_Bth)) deallocate(cm_spl_Bth)
        if (allocated(cm_spl_Bph)) deallocate(cm_spl_Bph)
        if (allocated(cm_spl_bmod_c)) deallocate(cm_spl_bmod_c)
        if (allocated(cm_spl_bmod_s)) deallocate(cm_spl_bmod_s)

        allocate(cm_rho(cm_n_rho))
        cm_rho = d%rho

        allocate(cm_s_aphi(n_s_aphi))
        cm_s_aphi = d%s

        allocate(cm_spl_aphi(n_s_aphi - 1, 5))
        cm_spl_aphi = spline_coeff(d%s, d%A_phi)

        allocate(cm_spl_Bth(cm_n_rho - 1, 5))
        cm_spl_Bth = spline_coeff(d%rho, d%B_theta)

        allocate(cm_spl_Bph(cm_n_rho - 1, 5))
        cm_spl_Bph = spline_coeff(d%rho, d%B_phi)

        ! Bmod grid: (n_rho, n_theta, n_phi). For the do_magfie evaluation we
        ! use the phi=0 slice (index 1), which equals the phi=2pi/nfp plane
        ! for a field with nfp-fold symmetry; works for axisymmetric too.
        ! Discrete Fourier transform in theta of the phi=0 slice. The theta grid
        ! starts at 0 and excludes 2*pi. Harmonics above n_theta/2 alias; the
        ! Nyquist harmonic (even n_theta) gets half weight and no sine part.
        cm_m_max = cm_n_theta / 2
        allocate(cm_spl_bmod_c(cm_n_rho - 1, 5, 0:cm_m_max))
        allocate(cm_spl_bmod_s(cm_n_rho - 1, 5, 0:cm_m_max))
        allocate(bmod_c(cm_n_rho), bmod_s(cm_n_rho))
        do m = 0, cm_m_max
            bmod_c = 0.0_dp
            bmod_s = 0.0_dp
            do j = 1, cm_n_theta
                theta_j = real(j - 1, dp) * cm_h_theta
                bmod_c = bmod_c + d%Bmod(:, j, 1) * cos(real(m, dp) * theta_j)
                bmod_s = bmod_s + d%Bmod(:, j, 1) * sin(real(m, dp) * theta_j)
            end do
            if (m == 0 .or. 2 * m == cm_n_theta) then
                bmod_c = bmod_c / real(cm_n_theta, dp)
                bmod_s = 0.0_dp
            else
                bmod_c = 2.0_dp * bmod_c / real(cm_n_theta, dp)
                bmod_s = 2.0_dp * bmod_s / real(cm_n_theta, dp)
            end if
            cm_spl_bmod_c(:, :, m) = spline_coeff(d%rho, bmod_c)
            cm_spl_bmod_s(:, :, m) = spline_coeff(d%rho, bmod_s)
        end do

        ! B00: (0,0) mode of Bmod = rho=0 surface average; approximate with rho=rho_min.
        B00 = d%Bmod(1, 1, 1) * bfac

    end subroutine read_boozer_chartmap_file

    subroutine boozer_read(filename)
        ! Reads Boozer in_file and converts SI to CGS

        integer :: ksurf, kmode
        real(dp) :: flux
        character(len=*) :: filename
        open (unit=18, file=filename, action='read', status='old')
        read (18, '(////)')
        read (18, *) m0b, n0b, nflux, nfp, flux, a, R0
        a = 100 * a  ! m -> cm
        R0 = 100 * R0  ! m -> cm

        psi_pr = 1.0e8_dp * flux / (2 * pi) * bfac  ! T -> Gauss, m -> cm

        nmode = (m0b + 1) * (n0b + 1)

        ! Allocate params and modes (deallocate first if size changed)
        if (allocated(params0)) then
            if (size(params0, 1) /= nflux) deallocate(params0, modes0)
        end if
        if (.not. allocated(params0)) then
            allocate (params0(nflux, ncol1 + 1))
            allocate (modes0(nflux, nmode, ncol2 + 2))
        end if
        do ksurf = 1, nflux
            read (18, '(/)')
            read (18, *) params0(ksurf, :)
            read (18, *)
            do kmode = 1, nmode
                read (18, *) modes0(ksurf, kmode, :)
            end do
        end do
        close (unit=18)
        call set_bc_current_factor(filename)
        call check_bc_volume_derivative(filename, flux)
        ! Set R0 to first harmonic
        R0 = modes0(1, 1, 3)*100
    end subroutine boozer_read

    subroutine set_bc_current_factor(filename)
        character(len=*), intent(in) :: filename

        integer :: handedness, iota_sign, ksurf, orientation
        integer :: reference_orientation
        real(dp) :: area

        reference_orientation = 0
        do ksurf = 1, nflux
            area = signed_poloidal_area(ksurf)
            if (area == 0.0_dp .or. params0(ksurf, 2) == 0.0_dp) then
                call fail_undetermined_handedness(filename, ksurf, area)
            end if
            orientation = int(sign(1.0_dp, area))
            iota_sign = int(sign(1.0_dp, params0(ksurf, 2)))
            ! area*iota is field-line winding; remove the field direction again
            ! to obtain the orientation of the (s, theta, phi) coordinate triple.
            handedness = -(orientation*iota_sign)*iota_sign
            if (reference_orientation == 0) reference_orientation = orientation
            if (orientation /= reference_orientation) then
                call fail_inconsistent_handedness(filename, ksurf, orientation)
            end if
        end do
        ItoB = current_to_covar*real(handedness, dp)
    end subroutine set_bc_current_factor

    subroutine check_bc_volume_derivative(filename, flux)
        ! Check the sign on every surface, including surfaces outside the run.
        ! Defer magnitude consistency to the radial intervals actually evaluated.
        ! The header flux and currents must agree with the dV/ds column.
        ! In Boozer coordinates sqrt(g)*B**2 is a flux function. The surface
        ! average of the Jacobian used in do_magfie is
        ! sign_theta*psi_pr*(Bphcov + iota*Bthcov)*<1/B**2>, and
        ! 4*pi**2*<sqrt(g)> must equal the (dV/ds)/nper column.
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

        character(len=*), intent(in) :: filename
        real(dp), intent(in) :: flux  ! header toroidal flux in T m^2 (unscaled)

        real(dp), parameter :: cm3_to_m3 = 1.0e-6_dp
        integer :: ksurf
        real(dp) :: dvds_file, dvds_neort, inv_b2_avg, psi_pr_raw

        bc_filename = filename
        if (allocated(bc_dvds)) deallocate(bc_dvds)
        allocate(bc_dvds(nflux))
        psi_pr_raw = 1.0e8_dp*flux/(2*pi)
        do ksurf = 1, nflux
            dvds_file = params0(ksurf, 6)
            inv_b2_avg = surface_average_inverse_b2(ksurf)
            dvds_neort = 4*pi**2*sign_theta*psi_pr_raw*ItoB &
                *(params0(ksurf, 3) + params0(ksurf, 2)*params0(ksurf, 4)) &
                *inv_b2_avg*cm3_to_m3
            bc_dvds(ksurf) = dvds_neort
            if (.not. ieee_is_finite(dvds_file)) then
                call fail_volume_derivative(ksurf, "nonfinite dV/ds")
            end if
            if (.not. ieee_is_finite(dvds_neort)) then
                call fail_volume_derivative(ksurf, "nonfinite dV/ds")
            end if
            if (dvds_file == 0.0_dp) then
                call fail_volume_derivative(ksurf, "zero dV/ds")
            end if
            if (dvds_neort == 0.0_dp) then
                call fail_volume_derivative(ksurf, "zero reconstructed dV/ds")
            end if
            if (sign(1.0_dp, dvds_neort) /= sign(1.0_dp, dvds_file)) then
                call fail_volume_derivative(ksurf, "sign mismatch")
            end if
        end do
    end subroutine check_bc_volume_derivative

    function surface_average_inverse_b2(ksurf) result(inv_b2_avg)
        ! <1/B**2> over theta from the axisymmetric |B| harmonics (in Gauss).
        integer, intent(in) :: ksurf
        real(dp) :: inv_b2_avg

        integer :: icos, isin, j, ktheta, ntheta
        real(dp) :: bmod, m, theta

        icos = 6
        isin = 0
        if (inp_swi /= 8) then
            icos = 9
            isin = 10
        end if
        ntheta = max(64, 8*m0b)
        inv_b2_avg = 0.0_dp
        do ktheta = 0, ntheta - 1
            theta = 2*pi*real(ktheta, dp)/real(ntheta, dp)
            bmod = 0.0_dp
            do j = 1, nmode
                if (nint(modes0(ksurf, j, 2)) /= 0) cycle
                m = modes0(ksurf, j, 1)
                bmod = bmod + modes0(ksurf, j, icos)*cos(m*theta)
                if (isin > 0) bmod = bmod + modes0(ksurf, j, isin)*sin(m*theta)
            end do
            if (.not. (bmod > 0.0_dp)) error stop "Invalid Boozer |B| in volume derivative"
            inv_b2_avg = inv_b2_avg + 1.0_dp/(1.0e4_dp*bmod)**2
        end do
        inv_b2_avg = inv_b2_avg/real(ntheta, dp)
    end function surface_average_inverse_b2

    subroutine check_bc_volume_support(surface)
        ! Validate both tabulated endpoints of the interval evaluated by spline_val_0.
        ! The diagnostic dV/ds column itself is not used to construct field splines.
        real(dp), intent(in) :: surface
        integer :: lower, ksurf
        real(dp) :: relative_error
        character(len=1024) :: message

        lower = max(1, min(nflux - 1, count(params0(:, 1) <= surface)))
        do ksurf = lower, lower + 1
            relative_error = abs(bc_dvds(ksurf)/params0(ksurf, 6) - 1.0_dp)
            if (relative_error <= bc_volume_tolerance) cycle
            write (message, "(a,a,a,i0,a,es16.8,4(a,es16.8),a)") &
                "Boozer volume magnitude mismatch in '", bc_filename, &
                "' at surface ", ksurf, " s=", params0(ksurf, 1), &
                ": reconstructed dV/ds=", bc_dvds(ksurf), &
                ", file dV/ds=", params0(ksurf, 6), &
                ", relative error=", relative_error, ", limit=", bc_volume_tolerance, &
                " (dV/ds in m^3)."
            error stop trim(message)
        end do
    end subroutine check_bc_volume_support

    subroutine fail_volume_derivative(ksurf, reason)
        integer, intent(in) :: ksurf
        character(len=*), intent(in) :: reason
        character(len=1024) :: message

        write (message, "(a,a,a,i0,a,es16.8,a,a,2(a,es16.8),a)") &
            "Inconsistent Boozer orientation in '", bc_filename, &
            "' at surface ", ksurf, " s=", params0(ksurf, 1), ": ", reason, &
            "; reconstructed dV/ds=", bc_dvds(ksurf), &
            ", file dV/ds=", params0(ksurf, 6), &
            " m^3; require finite nonzero values with equal signs."
        error stop trim(message)
    end subroutine fail_volume_derivative

    function signed_poloidal_area(ksurf) result(area)
        integer, intent(in) :: ksurf
        real(dp) :: area

        integer :: j, m, mode_sign
        real(dp) :: Rcos(0:m0b), Rsin(0:m0b), Zcos(0:m0b), Zsin(0:m0b)

        Rcos = 0.0_dp
        Rsin = 0.0_dp
        Zcos = 0.0_dp
        Zsin = 0.0_dp
        do j = 1, nmode
            m = abs(nint(modes0(ksurf, j, 1)))
            mode_sign = int(sign(1.0_dp, modes0(ksurf, j, 1)))
            Rcos(m) = Rcos(m) + modes0(ksurf, j, 3)
            if (inp_swi == 8) then
                Zsin(m) = Zsin(m) + mode_sign*modes0(ksurf, j, 4)
            else
                Rsin(m) = Rsin(m) + mode_sign*modes0(ksurf, j, 4)
                Zcos(m) = Zcos(m) + modes0(ksurf, j, 5)
                Zsin(m) = Zsin(m) + mode_sign*modes0(ksurf, j, 6)
            end if
        end do
        ! 1/2 integral(R*dZ - Z*dR) = pi*sum_m m*(Rc*Zs - Rs*Zc).
        area = 0.0_dp
        do m = 1, m0b
            area = area + real(m, dp)*(Rcos(m)*Zsin(m) - Rsin(m)*Zcos(m))
        end do
        area = pi*area
    end function signed_poloidal_area

    subroutine fail_undetermined_handedness(filename, ksurf, area)
        character(len=*), intent(in) :: filename
        integer, intent(in) :: ksurf
        real(dp), intent(in) :: area

        character(len=1024) :: message

        write (message, "(a,a,a,i0,a,es12.4,a,es12.4)") &
            "Cannot determine Boozer handedness in '", trim(filename), &
            "' at surface ", ksurf, ": signed area=", area, &
            ", iota=", params0(ksurf, 2)
        error stop trim(message)
    end subroutine fail_undetermined_handedness

    subroutine fail_inconsistent_handedness(filename, ksurf, orientation)
        character(len=*), intent(in) :: filename
        integer, intent(in) :: ksurf, orientation

        character(len=1024) :: message

        write (message, "(a,a,a,i0,a,i0,a,i0)") &
            "Inconsistent Boozer handedness in '", trim(filename), &
            "' at surface ", ksurf, ": poloidal orientation=", orientation, &
            ", iota sign=", int(sign(1.0_dp, params0(ksurf, 2)))
        error stop trim(message)
    end subroutine fail_inconsistent_handedness

    subroutine axisymmetric_hcurl(bmod, sqrtg, bder, hcovar, hcurl)
        ! Contravariant components of curl h, h = B/|B|, in Boozer (s, ph, th).
        ! This is not (curl B)/|B|: curl h = (curl B)/|B| + h x grad ln|B|.
        !
        ! With e^{123} = +1 in this coordinate order,
        !     (curl h)^i = (1/sqrtg) e^{ijk} d_j h_k
        ! and d_ph = 0 for an axisymmetric field, so
        !     (curl h)^s  = -(1/sqrtg) d_th h_ph
        !     (curl h)^ph =  (1/sqrtg) (d_th h_s - d_s h_th)
        !     (curl h)^th =  (1/sqrtg) d_s h_ph
        !
        ! B_ph and B_th are flux functions here, so h_ph = Bphcov/bmod and
        ! h_th = Bthcov/bmod depend on theta only through bmod. Both the radial
        ! and the poloidal component are therefore fully determined by
        ! quantities this routine already has, using
        !     bder(1) = (d_s bmod)/bmod,  bder(3) = (d_th bmod)/bmod.
        !
        ! The toroidal component needs d_th h_s. h_s = hcovar(1) follows from the
        ! geometry in the file (see do_magfie) but is not computed. It is
        ! left at zero, and `hcurl_toroidal_is_available` says so, so that a
        ! consumer can reject it instead of silently integrating a zero. Before
        ! this routine existed all three components were zero with TODO markers,
        ! and an independent axisymmetric identity in
        ! results/neort_x3_drift_vector_20260905 rejected the radial one as a
        ! physical curl.
        real(dp), intent(in) :: bmod, sqrtg
        real(dp), dimension(:), intent(in) :: bder
        real(dp), dimension(:), intent(in) :: hcovar
        real(dp), dimension(:), intent(out) :: hcurl

        ! d_th h_ph = Bphcov * d_th (1/bmod) = -h_ph * bder(3)
        hcurl(1) = hcovar(2) * bder(3) / sqrtg

        ! d_s h_ph = dBphcovds/bmod - h_ph * bder(1)
        hcurl(3) = (dBphcovds / bmod - hcovar(2) * bder(1)) / sqrtg

        ! Undetermined without the covariant radial component; see above.
        hcurl(2) = 0.0_dp

    end subroutine axisymmetric_hcurl

    subroutine booz_to_cyl(x, r)

        real(dp), intent(in) :: x(3)  ! Boozer coordinates (s, ph, th)
        real(dp), intent(out) :: r(3)  ! Cylindrical coordinates (R, phi, Z)

        real(dp) :: spl_val(3), x1

        integer :: j

        if (inp_swi /= 9) error stop  ! Only implemented for ASDEX-U type of data

        x1 = max(params0(1, 1), x(1))
        x1 = min(params0(nflux, 1), x1)

        do j = 1, nmode
            spl_val = spline_val_0(spl_coeff2(:, :, 1, j), x1)
            rmnc(j) = 1.0e2_dp * spl_val(1)
            spl_val = spline_val_0(spl_coeff2(:, :, 2, j), x1)
            rmns(j) = 1.0e2_dp * spl_val(1)
            spl_val = spline_val_0(spl_coeff2(:, :, 3, j), x1)
            zmnc(j) = 1.0e2_dp * spl_val(1)
            spl_val = spline_val_0(spl_coeff2(:, :, 4, j), x1)
            zmns(j) = 1.0e2_dp * spl_val(1)
        end do

        r(1) = sum(rmnc * cos(modes0(1, :, 1) * x(3)) + rmns * sin(modes0(1, :, 1) * x(3)))
        r(2) = 0.0_dp  ! TODO: phi
        r(3) = sum(zmnc * cos(modes0(1, :, 1) * x(3)) + zmns * sin(modes0(1, :, 1) * x(3)))

    end subroutine booz_to_cyl

    subroutine fast_sin_cos(m, x, sinterm_, costerm_)
        ! Fast sine and cosine that assumes equally spaced ascending mode numbers
        real(dp), intent(in) :: m(:), x
        real(dp), intent(out) :: sinterm_(:), costerm_(:)

        real(dp) :: dm
        complex(dp) :: fourier_factor, rotation
        integer :: j

        dm = m(2) - m(1)
        fourier_factor  = exp(imun*m(1)*x)
        rotation = exp(imun*dm*x)

        costerm_ = (0.0_dp, 0.0_dp)
        sinterm_ = (0.0_dp, 0.0_dp)
        do j = 1, size(m)
            costerm_(j) = real(fourier_factor)
            sinterm_(j) = aimag(fourier_factor)
            fourier_factor = fourier_factor*rotation
        end do
    end subroutine fast_sin_cos

end module do_magfie_mod

module do_magfie_pert_mod
    use iso_fortran_env, only: dp => real64
    use util
    use spline
    use do_magfie_mod, only: s, bfac, inp_swi

    implicit none

    real(dp), private :: s_prev = -1.0_dp
    real(dp), private, allocatable :: spl_val_c(:, :), spl_val_s(:, :)

    real(dp), allocatable, protected :: params(:, :), modes(:, :, :)
    integer, protected :: mb, nb, nflux, nfp, nmode

    real(dp), allocatable, protected :: spl_coeff1(:, :, :), spl_coeff2(:, :, :, :)

    ! Scaled mode amplitudes at s_prev (size=nmode) and the bfac they carry
    real(dp), private, allocatable :: Bmnc(:), Bmns(:)
    ! Bmnc - i*Bmns, zero-padded to a multiple of fourier_chains
    real(dp), private, allocatable :: coef_re(:), coef_im(:)
    integer, parameter :: fourier_chains = 8
    real(dp), private :: amplitude_bfac = 0.0_dp
    !$omp threadprivate (amplitude_bfac, coef_re, coef_im)

    integer :: ncol1, ncol2  ! number of columns in input file
    integer :: inp_swi_pert = -1  ! negative inherits the axisymmetric switch
    integer :: mph  ! toroidal perturbation mode (threadprivate)
    integer :: mph_shared = 0  ! shared copy for namelist input (when pertfile=.false.)

    ! Optional curvature drive: a second perturbation table of the same layout whose
    ! b-columns hold |B0| kappa.xi_perp on the unperturbed Boozer angles (see transport_rates).
    logical, protected :: curvature_drive = .false.
    real(dp), allocatable, protected :: params_k(:, :), modes_k(:, :, :)
    real(dp), allocatable, protected :: spl_coeff2_k(:, :, :, :)
    integer, protected :: nflux_k = 0
    real(dp), private :: s_prev_k = -1.0_dp
    real(dp), private, allocatable :: spl_val_ck(:, :), spl_val_sk(:, :)
    ! kmnc - i*kmns, zero-padded to a multiple of fourier_chains
    real(dp), private, allocatable :: kcoef_re(:), kcoef_im(:)

    ! Initialization flag for threadprivate allocatable arrays
    logical, save :: magfie_pert_arrays_initialized = .false.

    ! Magic sentinel for auto-initializing threadprivate state in worker threads
    integer, parameter :: MAGFIE_PERT_INIT_SENTINEL = 271828182
    integer, save :: magfie_pert_thread_init_state = 0

    ! Working buffers (per-thread cache and temporary arrays)
    !$omp threadprivate (magfie_pert_arrays_initialized, magfie_pert_thread_init_state)
    !$omp threadprivate (s_prev, spl_val_c, spl_val_s, Bmnc, Bmns)
    !$omp threadprivate (s_prev_k, spl_val_ck, spl_val_sk)
    !$omp threadprivate (kcoef_re, kcoef_im)

    ! Flux-surface dependent quantities
    !$omp threadprivate (mph)

    ! Shared data (NOT threadprivate): params, modes, mb, nb, nflux, nfp, nmode,
    ! spl_coeff1, spl_coeff2, ncol1, ncol2, mph_shared

contains

    subroutine magfie_pert_thread_init()
        ! Initialize threadprivate variables for this thread
        ! Must be called once per thread before using magfie_pert routines
        magfie_pert_arrays_initialized = .false.
        s_prev = -1.0_dp
        s_prev_k = -1.0_dp
    end subroutine magfie_pert_thread_init

    subroutine read_boozer_pert_file(path)
        ! Main thread only: Read perturbation Boozer file and prepare shared spline data
        ! This should be called ONCE before parallel region
        character(len=*), intent(in) :: path
        integer :: input_switch, j, k

        ncol1 = 5
        input_switch = resolved_perturbation_switch()
        select case (input_switch)
        case (8)
            ncol2 = 4 ! tok_circ
        case (9)
            ncol2 = 8 ! ASDEX
        case default
            error stop "inp_swi_pert must resolve to 8 or 9"
        end select

        ! allocates params, modes - SHARED arrays
        call boozer_read_pert(path)

        ! Update mph_shared from perturbation file (for use in parallel regions)
        mph_shared = nint(nfp * modes(1, 1, 2))

        ! Allocate shared spline coefficient arrays
        if (allocated(spl_coeff1)) then
            if (size(spl_coeff1, 1) /= nflux - 1 .or. &
                size(spl_coeff2, 3) /= ncol2 .or. &
                size(spl_coeff2, 4) /= nmode) deallocate(spl_coeff1, spl_coeff2)
        end if
        if (.not. allocated(spl_coeff1)) then
            allocate (spl_coeff1(nflux - 1, 5, ncol1))
            allocate (spl_coeff2(nflux - 1, 5, ncol2, nmode))
        end if

        do k = 1, ncol1
            spl_coeff1(:, :, k) = spline_coeff(params(:, 1), params(:, k + 1))
        end do

        do j = 1, nmode
            do k = 1, ncol2
                spl_coeff2(:, :, k, j) = spline_coeff(params(:, 1), modes(:, j, k + 2))
            end do
        end do
    end subroutine read_boozer_pert_file

    subroutine init_magfie_pert_at_s()
        ! Per-thread: Initialize perturbation field at current s value
        ! Assumes s is already set via set_s()
        ! Allocates threadprivate working buffers and computes s-dependent values
        real(dp) :: x(3)
        complex(dp) :: dummy

        ! Auto-initialize threadprivate state if not yet done for this thread
        if (magfie_pert_thread_init_state /= MAGFIE_PERT_INIT_SENTINEL) then
            call magfie_pert_thread_init()
            magfie_pert_thread_init_state = MAGFIE_PERT_INIT_SENTINEL
        end if

        if (magfie_pert_arrays_initialized) then
            if (size(Bmnc) /= nmode) magfie_pert_arrays_initialized = .false.
            if (ncol2 >= 8) then
                if (allocated(Bmns)) then
                    if (size(Bmns) /= nmode) magfie_pert_arrays_initialized = .false.
                else
                    magfie_pert_arrays_initialized = .false.
                end if
            end if
        end if
        ! Allocate threadprivate working buffers (safe for undefined allocation status)
        if (.not. magfie_pert_arrays_initialized) then
            if (allocated(Bmnc)) deallocate(Bmnc)
            allocate(Bmnc(nmode))
            if (ncol2 >= 8) then
                if (allocated(Bmns)) deallocate(Bmns)
                allocate(Bmns(nmode))
                if (allocated(coef_re)) deallocate(coef_re)
                if (allocated(coef_im)) deallocate(coef_im)
                allocate(coef_re(fourier_chains*((nmode - 1)/fourier_chains + 1)))
                allocate(coef_im(size(coef_re)))
                if (allocated(kcoef_re)) deallocate(kcoef_re)
                if (allocated(kcoef_im)) deallocate(kcoef_im)
                allocate(kcoef_re(size(coef_re)), kcoef_im(size(coef_re)))
            end if

            if (allocated(spl_val_c)) deallocate(spl_val_c)
            if (allocated(spl_val_s)) deallocate(spl_val_s)
            allocate(spl_val_c(3, nmode), spl_val_s(3, nmode))
            if (allocated(spl_val_ck)) deallocate(spl_val_ck)
            if (allocated(spl_val_sk)) deallocate(spl_val_sk)
            allocate(spl_val_ck(3, nmode), spl_val_sk(3, nmode))

            magfie_pert_arrays_initialized = .true.
        end if

        ! Initialize cache
        s_prev = -1.0_dp
        s_prev_k = -1.0_dp

        ! Compute mph at current s
        mph = nint(nfp * modes(1, 1, 2))

        x(1) = s
        x(2) = 0.0
        x(3) = 0.0
        call do_magfie_pert_amp(x, dummy)
    end subroutine init_magfie_pert_at_s

    subroutine set_mph(mph_value)
        integer, intent(in) :: mph_value
        mph = mph_value
        mph_shared = mph_value
    end subroutine set_mph

    subroutine init_mph_from_shared()
        mph = mph_shared
    end subroutine init_mph_from_shared

    subroutine do_magfie_pert_init(path)
        ! Backward compatibility wrapper: calls read_boozer_pert_file + init_magfie_pert_at_s
        character(len=*), intent(in) :: path

        call read_boozer_pert_file(path)
        call init_magfie_pert_at_s()
    end subroutine do_magfie_pert_init

    subroutine do_magfie_pert_amp(x, bamp)
        real(dp), dimension(:), intent(in) :: x
        complex(dp), intent(out) :: bamp

        real(dp) :: x1
        integer :: input_switch

        ! safety measure in order not to extrapolate
        x1 = max(params(1, 1), x(1))
        x1 = min(params(nflux, 1), x1)

        ! calculate B-field from modes. The orbit integrals evaluate this at a
        ! fixed s for every theta, so the scaled mode amplitudes are refreshed
        ! only when cached_spline would refresh them (or bfac changes).
        input_switch = resolved_perturbation_switch()
        if (input_switch == 8) then
            if (amplitudes_stale(x1)) then
                call cached_spline(x1, s_prev, spl_coeff2(:, :, 4, :), spl_val_c)
                Bmnc(:) = 1.0e4_dp * spl_val_c(1, :) * bfac
                amplitude_bfac = bfac
            end if
            bamp = sum(Bmnc * cos(modes(1, :, 1) * x(3)))
        else if (input_switch == 9) then
            if (amplitudes_stale(x1)) then
                call cached_spline(x1, s_prev, spl_coeff2(:, :, 7, :), spl_val_c)
                call cached_spline(x1, s_prev, spl_coeff2(:, :, 8, :), spl_val_s)
                Bmnc(:) = 1.0e4_dp * spl_val_c(1, :) * bfac
                Bmns(:) = 1.0e4_dp * spl_val_s(1, :) * bfac
                amplitude_bfac = bfac
                coef_re = 0.0_dp
                coef_im = 0.0_dp
                coef_re(:nmode) = Bmnc
                coef_im(:nmode) = -Bmns
            end if
            bamp = horner_fourier_sum(coef_re, coef_im, modes(1, 1, 1), &
                                      modes(1, 2, 1) - modes(1, 1, 1), x(3))
        end if

        s_prev = x1
    end subroutine do_magfie_pert_amp

    logical function amplitudes_stale(x1)
        ! Mirrors the refresh test of cached_spline, whose spline values the
        ! cached amplitudes are scaled from.
        real(dp), intent(in) :: x1
        amplitudes_stale = abs(x1 - s_prev) >= spline_cache_tol .or. &
                           bfac /= amplitude_bfac
    end function amplitudes_stale

    integer function resolved_perturbation_switch()
        if (inp_swi_pert < 0) then
            resolved_perturbation_switch = inp_swi
        else
            resolved_perturbation_switch = inp_swi_pert
        end if
    end function resolved_perturbation_switch

    subroutine do_magfie_pert(x, bmod)
        real(dp), dimension(:), intent(in) :: x
        real(dp), intent(out) :: bmod
        complex(dp) :: bamp

        call do_magfie_pert_amp(x, bamp)
        bmod = real(bamp*exp(imun*mph*x(2)))

    end subroutine do_magfie_pert

    subroutine boozer_read_pert(filename)
        character(len=*) :: filename
        real(dp) :: flux

        call read_pert_table(filename, mb, nb, nflux, nfp, flux, nmode, params, modes)
    end subroutine boozer_read_pert

    subroutine read_pert_table(filename, mb_, nb_, nflux_, nfp_, flux_, nmode_, params_, modes_)
        character(len=*), intent(in) :: filename
        integer, intent(out) :: mb_, nb_, nflux_, nfp_, nmode_
        real(dp), intent(out) :: flux_
        real(dp), allocatable, intent(inout) :: params_(:, :), modes_(:, :, :)
        integer :: ksurf, kmode
        real(dp) :: dummy

        open (unit=18, file=filename)
        read (18, '(////)')
        read (18, *) mb_, nb_, nflux_, nfp_, flux_, dummy, dummy
        nmode_ = (mb_ + 1)*(nb_ + 1)

        ! Allocate params and modes (deallocate first if size changed)
        if (allocated(params_)) then
            if (size(params_, 1) /= nflux_ .or. size(modes_, 2) /= nmode_ .or. &
                size(modes_, 3) /= ncol2 + 2) &
                deallocate(params_, modes_)
        end if
        if (.not. allocated(params_)) then
            allocate (params_(nflux_, ncol1 + 1))
            allocate (modes_(nflux_, nmode_, ncol2 + 2))
        end if
        do ksurf = 1, nflux_
            read (18, '(/)')
            read (18, *) params_(ksurf, :)
            read (18, *)
            do kmode = 1, nmode_
                read (18, *) modes_(ksurf, kmode, :)
                call check_equal_space_ascending(modes_(ksurf, :, 1), kmode)
                call check_equal(modes_(ksurf, :, 2), kmode)
            end do
        end do
        close (unit=18)
    end subroutine read_pert_table

    subroutine read_boozer_curvature_file(path)
        ! Main thread only, after read_boozer_pert_file: read the curvature table
        ! |B0| kappa.xi_perp. Its harmonics (m, n rows) must equal those of the
        ! perturbation file; its radial grid may differ.
        character(len=*), intent(in) :: path
        integer :: mb_k, nb_k, nfp_k, nmode_k, j, k
        real(dp) :: flux_k

        if (.not. allocated(modes)) error stop "read the perturbation file before the curvature file"
        call read_pert_table(path, mb_k, nb_k, nflux_k, nfp_k, flux_k, nmode_k, params_k, modes_k)
        if (nmode_k /= nmode .or. nfp_k /= nfp) &
            error stop "curvature file must have the harmonics of the perturbation file"
        if (any(abs(modes_k(1, :, 1:2) - modes(1, :, 1:2)) > 1.0e-10_dp)) &
            error stop "curvature file must have the harmonics of the perturbation file"

        if (allocated(spl_coeff2_k)) deallocate(spl_coeff2_k)
        allocate (spl_coeff2_k(nflux_k - 1, 5, ncol2, nmode))
        do j = 1, nmode
            do k = 1, ncol2
                spl_coeff2_k(:, :, k, j) = spline_coeff(params_k(:, 1), modes_k(:, j, k + 2))
            end do
        end do
        curvature_drive = .true.
    end subroutine read_boozer_curvature_file

    subroutine clear_curvature_drive()
        curvature_drive = .false.
    end subroutine clear_curvature_drive

    subroutine do_magfie_pert_kappa_amp(x, kamp)
        ! |B0| kappa.xi_perp at (s, theta) in the units of do_magfie_pert_amp.
        real(dp), dimension(:), intent(in) :: x
        complex(dp), intent(out) :: kamp
        real(dp) :: x1
        real(dp) :: kmnc(nmode), kmns(nmode)

        x1 = max(params_k(1, 1), x(1))
        x1 = min(params_k(nflux_k, 1), x1)
        if (resolved_perturbation_switch() == 8) then
            call cached_spline(x1, s_prev_k, spl_coeff2_k(:, :, 4, :), spl_val_ck)
            kmnc(:) = 1.0e4_dp * spl_val_ck(1, :) * bfac
            kamp = sum(kmnc * cos(modes(1, :, 1) * x(3)))
        else
            call cached_spline(x1, s_prev_k, spl_coeff2_k(:, :, 7, :), spl_val_ck)
            call cached_spline(x1, s_prev_k, spl_coeff2_k(:, :, 8, :), spl_val_sk)
            kmnc(:) = 1.0e4_dp * spl_val_ck(1, :) * bfac
            kmns(:) = 1.0e4_dp * spl_val_sk(1, :) * bfac
            ! kmnc - i*kmns, zero-padded to a multiple of fourier_chains, so the
            ! same Horner scheme as do_magfie_pert_amp sums the curvature modes.
            kcoef_re = 0.0_dp
            kcoef_im = 0.0_dp
            kcoef_re(:nmode) = kmnc
            kcoef_im(:nmode) = -kmns
            kamp = horner_fourier_sum(kcoef_re, kcoef_im, modes(1, 1, 1), &
                                      modes(1, 2, 1) - modes(1, 1, 1), x(3))
        end if
        s_prev_k = x1
    end subroutine do_magfie_pert_kappa_amp

    subroutine perturbation_amplitude_bound(x, amplitude)
        ! Triangle bound over all theta of the dimensional Fourier table.
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: amplitude
        complex(dp) :: unused
        call do_magfie_pert_amp(x, unused)
        if (ncol2 < 8) then
            amplitude = sum(abs(Bmnc))
        else
            amplitude = sum(sqrt(Bmnc**2 + Bmns**2))
        end if
    end subroutine perturbation_amplitude_bound

    subroutine check_equal_space_ascending(m, kmode)
        real(dp), dimension(:), intent(in) :: m
        integer, intent(in) :: kmode

        real(dp), parameter :: tol = 1.0e-10_dp
        real(dp) :: diff, diff2

        if (kmode < 3) return

        diff = m(kmode - 1) - m(kmode - 2)
        diff2 = m(kmode) - m(kmode - 1)
        if (abs(diff - diff2) > tol) then
            error stop "harmonics not equally spaced and ascending"
        end if
    end subroutine check_equal_space_ascending

    subroutine check_equal(m, kmode)
        real(dp), dimension(:), intent(in) :: m
        integer, intent(in) :: kmode

        real(dp), parameter :: tol = 1.0e-10_dp

        if (kmode < 2) return

        if (abs(m(kmode) - m(kmode - 1)) > tol) then
            error stop "harmonics not equal"
        end if
    end subroutine check_equal

    function horner_fourier_sum(coef_re, coef_im, m1, dm, x) result(total)
        ! sum_j (coef_re(j) + i*coef_im(j))*exp(i*(m1 + (j - 1)*dm)*x) for
        ! equally spaced ascending mode numbers. Horner's scheme in
        ! z = exp(i*dm*x) runs as fourier_chains interleaved chains in
        ! z**fourier_chains: their recurrences are independent, so the sum
        ! is throughput- rather than latency-bound and vectorizes. The
        ! coefficients are zero-padded to a multiple of fourier_chains.
        real(dp), intent(in) :: coef_re(:), coef_im(:), m1, dm, x
        complex(dp) :: total
        real(dp) :: hr(fourier_chains), hi(fourier_chains), t(fourier_chains)
        real(dp) :: step_re, step_im
        complex(dp) :: rotation, power, step
        integer :: base, l

        rotation = exp(imun*dm*x)
        step = rotation
        do l = 2, fourier_chains
            step = step*rotation
        end do
        step_re = real(step, dp)
        step_im = aimag(step)
        hr = 0.0_dp
        hi = 0.0_dp
        do base = size(coef_re) - fourier_chains, 0, -fourier_chains
            t = hr*step_re - hi*step_im + coef_re(base + 1:base + fourier_chains)
            hi = hr*step_im + hi*step_re + coef_im(base + 1:base + fourier_chains)
            hr = t
        end do
        total = cmplx(hr(1), hi(1), dp)
        power = (1.0_dp, 0.0_dp)
        do l = 2, fourier_chains
            power = power*rotation
            total = total + cmplx(hr(l), hi(l), dp)*power
        end do
        if (m1 /= 0.0_dp) total = total*exp(imun*m1*x)
    end function horner_fourier_sum
end module do_magfie_pert_mod
