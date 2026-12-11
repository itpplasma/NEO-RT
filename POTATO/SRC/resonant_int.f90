!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! modules
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
module resint_mod
    !
    type respoints_fix_jperp_mode_class
    integer :: nrespoi
    integer :: nprofile_absorbed = 0
! Class signature, carried so the box-counted torque can be split by particle
! type.  trapped_res is the lambda-sign-reversal verdict from find_bounce for the
! orbits of this class (orbit topology is constant within a class, since classes
! are delimited by the topology changes); sigma is the parallel velocity sign,
! meaningful for passing classes only.  ifuntype is kept for diagnostics but must
! not be used to classify - see channel_of.  All are threadprivate module state
! overwritten at the next J_perp point, so they must be captured here.
    integer :: ifuntype_res=0
    logical :: trapped_res=.false.
    double precision :: sigma_res=0.d0
    double precision :: toten_res,perpinv_res
    double precision, dimension(:),   allocatable :: w_res
    double precision, dimension(:,:), allocatable :: z_res
    double precision, dimension(:),   allocatable :: taub
end type
!
type respoint_single
double precision :: toten_res,perpinv_res,w_res
integer :: ifuntype_res=0
logical :: trapped_res=.false.
double precision :: sigma_res=0.d0
double precision, dimension(5) :: z_res
double precision :: taub
end type
!
type respoints_fix_jperp
integer :: nclasses
type(respoints_fix_jperp_mode_class), dimension(:,:), allocatable :: respoints_jp
end type
!
integer          :: nmodes,nperp_max=0
double precision :: twopim2,rm3,taub_new,delphi_new
!$omp threadprivate(twopim2,rm3,taub_new,delphi_new)
! Energy and perpendicular invariant of the resonant orbit, set by pertham and
! read by velo_res for the perturbed-Hamiltonian Fourier integral.  Held separate
! from the global class invariants toten,perpinv so the per-mode resonance loop
! never writes those -- they stay the shared, read-only class values, which lets
! the loop be parallelized without making toten,perpinv threadprivate.
double precision :: toten_orb,perpinv_orb
!$omp threadprivate(toten_orb,perpinv_orb)
! By-products of the resonance condition get_rescond ($\psi^\ast$, bounce time,
! toroidal shift), recovered for the orbit weight.  get_rescond is an internal
! procedure of integrate_class_resonances that is also passed as the dummy root
! function to find_all_roots; with gfortran's trampoline for that dummy-procedure
! call, a host-local PRIVATE variable written through it is not seen as private,
! so these must be threadprivate module state instead of privatized host locals.
double precision :: psiast_res,taub_res,delphi_res
!$omp threadprivate(psiast_res,taub_res,delphi_res)
integer, dimension(:), allocatable :: marr,narr
double precision, dimension(:), allocatable :: delint_mode
!
type(respoints_fix_jperp_mode_class), dimension(:,:), allocatable :: respoints_jp
type(respoints_fix_jperp),            dimension(:),   allocatable :: respoints_all, &
    respoints_all_tmp
type(respoint_single),                dimension(:),   allocatable :: respoint
integer :: resline_unit=31415,resline_diag_unit=31416
logical :: resline_unit_is_private=.false.,resline_diag_unit_is_private=.false.
! Per-energy-slice resonance bookkeeping.  The energy loop may run slices in
! parallel; each slice owns its J_perp grid, extracted resonant points, and
! temporary resonance-line unit.  nmodes,marr,narr are read-only after setup.
! resfactor_unit is the slice's debug table of every resonance's torque-weight
! factors (write_resonance_factors), merged in energy order like fort.31415.
integer :: resfactor_unit=-1
character(len=*), parameter :: RESFACTOR_FORMAT='(3ES24.15E3,2I6,14ES24.15E3)'
character(len=*), parameter :: RESFACTOR_HEADER='# toten perpinv psiast m n'// &
    ' dpsiastdx dresconddx absHn2 fmaxw taub delphi A1ast A2ast temp dens'// &
    ' phi_elec Phi_eff cE_ref one_res'
!$omp threadprivate(nperp_max,delint_mode,respoints_jp,respoints_all, &
!$omp               respoints_all_tmp,respoint,resline_unit,resline_diag_unit, &
!$omp               resline_unit_is_private,resline_diag_unit_is_private, &
!$omp               resfactor_unit)
!
! Particle-type channels for the box-counted torque.  A trapped orbit reverses
! v_par, so its pitch cosine lambda=v_par/v changes sign along the orbit; a
! passing orbit keeps one sign.  That sign change is the definition and the only
! sound test, and find_bounce records it per orbit in orbit_dim_mod::
! lambda_reversed while it integrates.
!
! Class boundary types (ifuntype) must NOT be used for this.  Boundary type 2 is
! vpar2=0 at the Poincare CUT, i.e. where an orbit stops existing there; on the
! high-field part of the cut that is the trapped-passing boundary itself, so
! PASSING classes are bounded by it just as trapped ones are.  Classifying on
! ifuntype therefore swept passing classes into the trapped channel and left a
! spurious "neither" channel for separatrix/X-point-bounded classes (types 3,4),
! which are ordinary trapped or passing orbits on one side of the separatrix.
!
! Only passing orbits carry a meaningful sigma (co- vs counter-going).  A trapped
! orbit visits both signs of v_par and is represented in BOTH sigma class sets by
! the double-counting scheme, so its two halves are summed into one channel.
integer, parameter :: NCHAN=3
integer, parameter :: ICH_TRAPPED=1, ICH_PASS_VPAR_POS=2, &
                      ICH_PASS_VPAR_NEG=3
character(len=12), parameter, dimension(NCHAN) :: CHAN_NAME = &
    [character(len=12) :: 'trapped','pass_vpar>0','pass_vpar<0']
!
contains
!
integer function channel_of(trapped_in,sigma_in)
    ! Particle-type channel from the orbit's own lambda-sign-reversal test.
    implicit none
    logical, intent(in) :: trapped_in
    double precision, intent(in) :: sigma_in
    if(trapped_in) then
        channel_of=ICH_TRAPPED
    elseif(sigma_in.gt.0.d0) then
        channel_of=ICH_PASS_VPAR_POS
    else
        channel_of=ICH_PASS_VPAR_NEG
    endif
end function channel_of
!
end module resint_mod
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! rotines
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine velo_res(dtau,z,vz)
    !
    ! Computes the extended RHS for equations of motion and Fourier amplitude
    ! of the perturbed Hamiltonian $\hat H_\bm$, Eq.(102) (former Eq.(93))
    !
    use orbit_dim_mod,     only : neqm,next,numbasef
    use resint_mod,        only : twopim2,rm3,taub_new,delphi_new,toten_orb,perpinv_orb
    use velo_last_mod,     only : velo_last_ok,bmod_last,phi_elec_last
    !
    implicit none
    !
    complex(8), parameter :: imun=(0.d0,1.d0)
    !
    double precision :: dtau,bmod,phi_elec
    double precision, dimension(neqm+next) :: z,vz
    complex(8) :: bmod_n,comfac
    !
    call velo(dtau,z(1:neqm),vz(1:neqm))
    if(velo_last_ok) then
        ! velo has just evaluated |B| and Phi at this same point
        bmod=bmod_last
        phi_elec=phi_elec_last
    else
        call get_bmod_and_Phi(z(1:3),bmod,phi_elec)
    endif
    ! velo has already evaluated the profiles at z; a lost orbit is discarded.
    call bmod_pert_confined(z(1),z(3),bmod_n)
    !
    comfac=(2.d0*(toten_orb-phi_elec)/bmod-perpinv_orb)*bmod_n &
        *exp(imun*(rm3*z(2)-(twopim2+delphi_new*rm3)*z(6)/taub_new))
    !
    vz(6)=1.d0
    vz(7)=real(comfac)
    vz(8)=aimag(comfac)
    !
end subroutine velo_res
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
  subroutine bmod_pert_confined(R,Z,bmod_n)
!
! Perturbation amplitude along an orbit that may already have been lost.
!
! With profile_exit_absorb the profile evaluation (elefie in velo) flags an
! orbit that crossed the LCFS, and pertham discards the whole orbit afterwards.
! Such an orbit can continue outside the bmod_n.dat R-Z grid (for example into
! the central column) before find_bounce closes it, so the perturbation must not
! be evaluated there: its contribution is zeroed anyway. The fail-closed stop of
! bmod_pert stays in force for every orbit that has not left the plasma.
      ! The same holds for a trial point where velo already flagged a field error
      ! (outside the wall or the equilibrium): the integrator step is rejected and
      ! find_bounce discards the orbit, e.g. after an overshooting Newton step.
!
  use potato_profile_data_mod, only : profile_support_left
  use field_eq_mod, only : ierrfield
!
  implicit none
!
  double precision :: R,Z
  complex(8)   :: bmod_n
!
  if (profile_support_left .or. ierrfield /= 0) then
    bmod_n=(0.d0,0.d0)
    return
  endif
!
  call bmod_pert(R,Z,bmod_n)
!
  end subroutine bmod_pert_confined
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine pertham(z,absHn2,orbit_admitted)
    !
    ! Computes modulus squared of the Fourier amplitude of the normalized perturbed
    ! Hamiltoninan, $|\hat H_\bm|^2$, with $\hat H_\bm$ defined by Eq.(102) (former Eq.(93)).
    !
    use potato_input_mod, only : bounce_period_admitted
    use potato_profile_data_mod, only: reset_profile_support, profile_support_left
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use orbit_dim_mod,     only : neqm,next     ,write_orb,iunit1
    use global_invariants, only : dtau
    use resint_mod,        only : taub_new,delphi_new,toten_orb,perpinv_orb
    !
    !
    implicit none
    !
    complex(8), parameter :: imun=(0.d0,1.d0)
    !
    logical, intent(out) :: orbit_admitted
    integer :: ierr
    double precision, intent(out) :: absHn2
    double precision :: bmod,phi_elec,taub,delphi
    double precision, intent(in) :: z(neqm)
    double precision, dimension(:), allocatable :: extraset
    !
    external :: velo,velo_res
    !
    orbit_admitted=.false.
    absHn2=0.d0
    call reset_profile_support()
    call get_bmod_and_Phi(z(1:3),bmod,phi_elec)
    if (profile_support_left) return
    !
    toten_orb=z(4)**2+phi_elec
    perpinv_orb=z(4)**2*(1.d0-z(5)**2)/bmod
    !
    next=0
    allocate(extraset(next))
    !
    call find_bounce(next,velo,dtau,z,taub,delphi,extraset,ierr)
    if(ierr.ne.0 .or. profile_support_left) then
        absHn2 = 0.d0
        deallocate(extraset)
        return
    endif
    !
    if (.not. bounce_period_admitted(taub)) then
        absHn2 = 0.d0
        deallocate(extraset)
        return
    endif
    !
    taub_new=taub
    delphi_new=delphi
    deallocate(extraset)
    !
    next=3
    allocate(extraset(next))
    extraset=0.d0
    !
    call find_bounce(next,velo_res,dtau,z,taub,delphi,extraset,ierr)
    if(ierr.ne.0 .or. profile_support_left) then
        absHn2 = 0.d0
        deallocate(extraset)
        return
    endif
    !
    if (.not. bounce_period_admitted(taub)) then
        absHn2 = 0.d0
        deallocate(extraset)
        return
    endif
    !
    absHn2=(extraset(2)/taub)**2+(extraset(3)/taub)**2
    orbit_admitted=ieee_is_finite(absHn2).and.taub.gt.0.d0
    !
    deallocate(extraset)
    !
end subroutine pertham
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine integrate_class_resonances
    !
    ! Computes sum over resonances $x=x^{res}_{(\bm,k)}$ in Eq.(104) for a given class $k$
    !
    use find_all_roots_mod, only : customgrid,ncustom,niter,relerr_allroots, &
        xcustom,nroots,roots
    use get_matrix_mod,     only : relmargin,iclass
    use form_classes_doublecount_mod, only : ifuntype,R_class_beg,R_class_end,sigma_class
    use resint_mod,         only : nmodes,marr,narr,twopim2,rm3,delint_mode,respoints_jp, &
        psiast_res,taub_res,delphi_res,resline_unit, &
        resline_unit_is_private,resline_diag_unit,resfactor_unit,RESFACTOR_FORMAT
    use orbit_dim_mod,      only : neqm,lambda_reversed
    use global_invariants,  only : dtau,toten,perpinv,cE_ref,Phi_eff
    use sample_matrix_mod,  only : npoi,xarr,find_valid_class_roots
    use logging_mod,        only : tee_message
    use interp_cache_mod,   only : interp_cache_reset
    use field_sub,          only : psif
    use field_eq_mod,       only : psi_axis,psi_sep
    use potato_profile_data_mod, only: profile_support_left, reset_profile_support
    use potato_input_mod,   only : zero_canonical_axis_drive, profile_exit_absorb, &
        write_resonance_factors
    use resonance_mode_bounds_mod, only : canonical_flux_outside_lcfs
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    !
    implicit none
    !
    double precision, parameter :: pi=3.14159265358979d0, twopi=2.d0*pi, &
        pi32_over4m=-0.25d0*pi**1.5d0
    !
    logical          :: orbit_admitted
    integer          :: mode,iroot,ierr
    double precision :: relmargin_loc,widthclass,xbeg,xend
    double precision :: rescond,dresconddx,dpsiastdx
    double precision :: one_res,sigma,delta_R,Rst,xi,dxi_dx,dpsiast_dRst,absHn2
    double precision :: bmod_st,phi_elec_st
    double precision :: fmaxw,A1ast,A2ast
    double precision :: dens,temp,ddens,dtemp,phi_elec,dPhi_dpsi
    double precision, dimension(neqm) :: z
    !
    sigma=sigma_class(iclass)
    delta_R=R_class_end(iclass)-R_class_beg(iclass)
    !old=>  relmargin_loc=1.d-8
    !old=>  widthclass=1.d0
    relmargin_loc=relmargin !<=new
    widthclass=abs(R_class_end(iclass)/R_class_beg(iclass)-1.d0) !<=new
    !
    call classbounds(ifuntype(iclass),relmargin_loc,widthclass,xbeg,xend)
    !
    customgrid=.true.
    ncustom=npoi
    allocate(xcustom(ncustom))
    xcustom=xarr
    !
    ! Mode loop. It stays inactive as a nested OpenMP region because respoints_jp and
    ! delint_mode are slice-private; outer energy parallelism owns the concurrency.
    ! Each iteration runs its own find_all_roots and per-root starter+pertham state.
    ! toten,perpinv and the root-search grid are copied into each worker as read-only
    ! class invariants. The threadprivate form-class bounds it reads
    ! (ifuntype,R_class_beg,R_class_end,sigma_class) are copyin'd.  The get_rescond by-products psiast_res,taub_res,delphi_res are
    ! threadprivate module state (resint_mod), NOT host-local privates: get_rescond
    ! is passed as the dummy root function to find_all_roots, and gfortran's
    ! trampoline for that call does not honor a host-local private.  reslines
    ! write(31415) and tee_message go in a critical section.  Each thread resets its
    ! interp cache at entry so it drops the previous class's grid before reusing it.
    !$omp parallel if(.false.) default(shared) &
    !$omp   private(mode,iroot,ierr,rescond,dresconddx,dpsiastdx,orbit_admitted) &
    !$omp   private(one_res,Rst,xi,dxi_dx,dpsiast_dRst,absHn2,fmaxw,A1ast,A2ast) &
    !$omp   private(dens,temp,ddens,dtemp,phi_elec,dPhi_dpsi,z) &
    !$omp   copyin(ifuntype,R_class_beg,R_class_end,sigma_class,dtau,toten,perpinv, &
    !$omp          customgrid,ncustom,niter,relerr_allroots,xcustom)
    call interp_cache_reset
    !$omp do schedule(dynamic)
    do mode=1,nmodes
        twopim2=twopi*dble(marr(mode))
        rm3=dble(narr(mode))
        delint_mode(mode)=0.d0
        !
        call find_valid_class_roots(get_rescond,xbeg,xend,ierr)
        !
        if(ierr.ne.0) then
            !$omp critical (reslines_log)
            call tee_message( &
                'integrate_class_resonances: error in find_all_roots')
            !$omp end critical (reslines_log)
            respoints_jp(mode,iclass)%nrespoi=0
            respoints_jp(mode,iclass)%toten_res=toten
            respoints_jp(mode,iclass)%perpinv_res=perpinv
            respoints_jp(mode,iclass)%ifuntype_res=ifuntype(iclass)
            respoints_jp(mode,iclass)%sigma_res=sigma_class(iclass)
            respoints_jp(mode,iclass)%trapped_res=.false.
            cycle
        endif
        !
        respoints_jp(mode,iclass)%nrespoi=nroots
        respoints_jp(mode,iclass)%toten_res=toten
        respoints_jp(mode,iclass)%perpinv_res=perpinv
        respoints_jp(mode,iclass)%ifuntype_res=ifuntype(iclass)
        respoints_jp(mode,iclass)%sigma_res=sigma_class(iclass)
! Cleared here and OR-accumulated over this class's resonant orbits below.
        respoints_jp(mode,iclass)%trapped_res=.false.
        if(nroots.eq.0) cycle
        allocate(respoints_jp(mode,iclass)%w_res(nroots), &
            respoints_jp(mode,iclass)%z_res(5,nroots), &
            respoints_jp(mode,iclass)%taub(nroots))
        if (profile_exit_absorb) then
            ! Failed starters in this mode cannot leave an undefined weight.
            respoints_jp(mode,iclass)%w_res=0.d0
            respoints_jp(mode,iclass)%taub=0.d0
        endif
        do iroot=1,nroots
            call reset_profile_support()
            call get_rescond(roots(iroot),rescond,dresconddx)
            call xi_func(ifuntype(iclass),roots(iroot),xi,dxi_dx)
            !
            Rst=R_class_beg(iclass)+delta_R*xi
            !
            call starter_doublecount(toten,perpinv,sigma,Rst,   &
                psiast_res,dpsiast_dRst,z,ierr)
            !
            if(ierr.ne.0) then
                !$omp critical (reslines_log)
                call tee_message( &
                    'integrate_class_resonances: error in starter_doublecount')
                !$omp end critical (reslines_log)
                cycle
            endif
            !
            if(.true.) then
                if(resline_unit_is_private) then
                    write(resline_unit,*) toten,perpinv,psiast_res,marr(mode),narr(mode)
                    call get_bmod_and_Phi(z(1:3),bmod_st,phi_elec_st)
                    write(resline_diag_unit,*) toten,perpinv,psiast_res,marr(mode),narr(mode), &
                        Rst,z(3),psif,psiast_res-psif,roots(iroot),iclass,taub_res,delphi_res, &
                        z(4),z(5),bmod_st,phi_elec_st
                else
                    !$omp critical (reslines_log)
                    write(resline_unit,*) toten,perpinv,psiast_res,marr(mode),narr(mode)
                    call get_bmod_and_Phi(z(1:3),bmod_st,phi_elec_st)
                    write(resline_diag_unit,*) toten,perpinv,psiast_res,marr(mode),narr(mode), &
                        Rst,z(3),psif,psiast_res-psif,roots(iroot),iclass,taub_res,delphi_res, &
                        z(4),z(5),bmod_st,phi_elec_st
                    !$omp end critical (reslines_log)
                endif
            endif
            !
            respoints_jp(mode,iclass)%z_res(:,iroot)=z
            !
            dpsiastdx=dpsiast_dRst*delta_R*dxi_dx !$\difp{\psi^\ast}{x}$
            !
            if(canonical_flux_outside_lcfs(psiast_res,psi_axis,psi_sep)) then
                ! SOL resonance (rho_pol > 1): the orbit leaves the field domain,
                ! so pertham/find_bounce cannot close it and would only grind to
                ! the integrator cap before returning zero.  It is also outside
                ! the comparison domain, so weight it zero without the integration.
                ! psiast_res, psi_axis and psi_sep share the field flux gauge.
                ! Use the axis-to-edge direction rather than assuming a zero axis.
                respoints_jp(mode,iclass)%w_res(iroot)=0.d0
                respoints_jp(mode,iclass)%taub(iroot)=taub_res
                cycle
            endif
            call pertham(z,absHn2,orbit_admitted)
            ! pertham integrates this resonant orbit through find_bounce, which
            ! records whether lambda=v_par/v changed sign along it: the trapped test.
            respoints_jp(mode,iclass)%trapped_res = &
                respoints_jp(mode,iclass)%trapped_res .or. lambda_reversed
            if (profile_support_left) then
                respoints_jp(mode,iclass)%nprofile_absorbed = &
                    respoints_jp(mode,iclass)%nprofile_absorbed+1
                respoints_jp(mode,iclass)%taub(iroot)=taub_res
                cycle
            endif
            ! A rejected trace has absHn2=0 and thus zero weight, but its psi^* may
            ! lie outside the profile table (below the axis label with strong E_r),
            ! where the strict profile lookup below would stop the whole run.
            if (.not. orbit_admitted) then
                respoints_jp(mode,iclass)%w_res(iroot)=0.d0
                respoints_jp(mode,iclass)%taub(iroot)=taub_res
                cycle
            endif
            ! This optional closure concerns the canonical F0 derivative only.
            ! Both physical bounce traces must have passed before applying it.
            if (zero_canonical_axis_drive(psiast_res,psi_axis,psi_sep, &
                                           orbit_admitted)) then
                respoints_jp(mode,iclass)%w_res(iroot)=0.d0
                respoints_jp(mode,iclass)%taub(iroot)=taub_res
                cycle
            endif
            call equilmaxw(psiast_res,fmaxw)
            call denstemp_of_psi(psiast_res,dens,temp,ddens,dtemp)
            call phielec_of_psi(psiast_res,phi_elec,dPhi_dpsi)
            if (profile_support_left) then
                respoints_jp(mode,iclass)%nprofile_absorbed = &
                    respoints_jp(mode,iclass)%nprofile_absorbed+1
                respoints_jp(mode,iclass)%taub(iroot)=taub_res
                cycle
            endif
            !
            ! toten,perpinv are never written in this loop (pertham writes toten_orb,
            ! perpinv_orb instead), so they still hold the class invariants set on entry --
            ! no save/restore needed.
            !
            ! Non-local thermodynamic forces Eq.(95) (former Eq.(87)):
            A2ast=dtemp/temp
            A1ast=ddens/dens+dPhi_dpsi/temp-1.5d0*A2ast
            !
            ! Expression under summation signs except the last line in Eq.(104) (former Eq.(94)):
            one_res=abs(dpsiastdx/dresconddx)*absHn2*fmaxw            &
            !ERROR, SEE in RED=>             *(Phi_eff*taub_res*(A1ast+A2ast*(toten-phi_elec)/temp)+delphi_res/temp)
            *Phi_eff*taub_res*(A1ast+A2ast*(toten-phi_elec)/temp) !<=ERROR CORRECTED
            !
            ! emulator of box average (Heaviside function replaced with one in (104) - result is integral torque in
            ! the whole volume normalized by the reference energy $\cE_{ref}$):
            one_res=one_res*taub_res
            ! end emulator of box average
            !
            ! multiply expression under summation over modes with toroidal mode number, with factor $-\pi^{3/2}/4$
            ! and with reference energy:
            one_res=one_res*abs(rm3)*pi32_over4m*cE_ref
            !
            ! A near-tangent root (dresconddx -> 0) gives an infinite
            ! dpsiastdx/dresconddx; for a wall-crossing resonance absHn2=0, so the
            ! product is Inf*0 = NaN.  Such a degenerate resonance carries no
            ! physical weight -- zero it so one bad root cannot poison the torque.
            if (.not. ieee_is_finite(one_res)) one_res=0.d0
            !
            if (write_resonance_factors) write(resfactor_unit, RESFACTOR_FORMAT) &
                toten,perpinv,psiast_res,marr(mode),narr(mode), &
                dpsiastdx,dresconddx,absHn2,fmaxw,taub_res,delphi_res, &
                A1ast,A2ast,temp,dens,phi_elec,Phi_eff,cE_ref,one_res
            !
            respoints_jp(mode,iclass)%w_res(iroot)=one_res
            respoints_jp(mode,iclass)%taub(iroot)=taub_res
            delint_mode(mode)=delint_mode(mode)+one_res
        enddo
    enddo
    !$omp end do
    !$omp end parallel
    !
    customgrid=.false.
    deallocate(xcustom)
    !
    !------------
contains
    !------------
    !
    subroutine get_rescond(x,rescond,dresconddx)
        !
        ! Computes resonance condition $F(x)=\Delta\varphi_b+2\pi m_2/m_3$
        ! and its derivative $F^\prime(x)$ for $F(x)=0$ root finding.
        ! Computes as by-products normalized toroidal momentum $\psi^\ast$,
        ! bounce time $\tau_b$ and toroidal displacement $\Delta\varphi_b$.
        !
        use sample_matrix_mod, only : n1
        !
        implicit none
        !
        double precision :: x,rescond,dresconddx
        double precision, dimension(n1) :: vec,dvec
        !
        call interpolate_class_doublecount(x,vec,dvec)
        !
        psiast_res=vec(1) ! $\psi^\ast$
        taub_res=vec(2) ! $\tau_b$
        delphi_res=vec(3) ! $\Delta\varphi_b$
        rescond=delphi_res+twopim2/rm3
        dresconddx=dvec(3)
        !
    end subroutine get_rescond
    !
    !------------
    !
end subroutine integrate_class_resonances
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine get_matrix_res
    !
    use sample_matrix_out_mod,        only : n1,n2,x,amat,icount
    use sample_matrix_mod,            only : sample_matrix_grid_usable, &
        sample_matrix_nonconverged
    use global_invariants,            only : toten,perpinv
    use form_classes_doublecount_mod, only : nclasses
    use get_matrix_mod,               only : iclass
    use resint_mod,                   only : nmodes,nperp_max,respoints_jp, &
        respoints_all,respoints_all_tmp
    use cc_mod,                       only : wrbounds,dowrite
    use orbit_dim_mod,                only : write_orb
    use logging_mod,                  only : tee_message
    use bounds_fixpoints_mod,         only : region_set_t
    !
    logical :: classes_talk
    !
    integer :: ierr,mode
    character(len=256) :: msg
    type(region_set_t) :: regions
    !
    wrbounds=.false.
    dowrite=.false.
    write_orb=.false.
    classes_talk=.false.
    !
    perpinv=x
    !
    call find_bounds_fixpoints(regions,ierr)
    !
    ! A boundary or class-formation failure belongs to ONE perpinv value, not to
    ! the run. equimoments.f90 already treats the identical condition as a point
    ! to skip; only this caller stopped, and it discarded whole campaigns: the
    ! delivered-IO ITER runs died 26 hours in at toten 78/480 because a sepcross
    ! Newton solve landed at 1.75e-11 against a 4.51e-13 tolerance. Record the
    ! point as carrying no resonances, exactly as the dropped-class branch below
    ! does, and let the sampler continue. nclasses is threadprivate, so this is
    ! per-thread state.
    if(ierr.ne.0) then
        write(msg, '(A,I0)') &
            'get_matrix_res: find_bounds_fixpoints ierr = ', ierr
        call tee_message(trim(msg))
        nclasses=0
    else
        call form_classes_doublecount(regions,classes_talk,ierr)
        !
        if(ierr.ne.0) then
            write(msg, '(A,I0)') &
                'get_matrix_res: form_classes ierr = ', ierr
            call tee_message(trim(msg))
            nclasses=0
        endif
    endif
    !
    allocate(respoints_jp(nmodes,nclasses))
    amat=0.d0
    !
    do iclass=1,nclasses
        !
        call sample_class_doublecount(1,ierr)
        !
        if(sample_matrix_grid_usable(ierr)) then
            if(ierr.eq.sample_matrix_nonconverged) then
                write(msg, '(A,I0)') &
                    'get_matrix_res: accepting nonconverged class sample, class=', iclass
                call tee_message(trim(msg))
            endif
            !
            call integrate_class_resonances
            !
            do mode=1,nmodes
                ! amat(:,1) - sum over classes and resonances within each class:
                if(respoints_jp(mode,iclass)%nrespoi.gt.0) then
                    amat(mode,1)=amat(mode,1)+sum(respoints_jp(mode,iclass)%w_res)
                endif
            enddo
        else
            write(msg, '(A,I0)') &
                'get_matrix_res: sample_class_doublecount error ', ierr
            call tee_message(trim(msg))
            do mode=1,nmodes
                respoints_jp(mode,iclass)%nrespoi=0
                respoints_jp(mode,iclass)%toten_res=toten
                respoints_jp(mode,iclass)%perpinv_res=perpinv
            enddo
        endif
    enddo
    !
    icount=icount+1
    if(icount.gt.nperp_max) then
        if(nperp_max.le.0) then
            nperp_max=1
            if(allocated(respoints_all)) deallocate(respoints_all)
            allocate(respoints_all(nperp_max))
        else
            allocate(respoints_all_tmp(nperp_max))
            respoints_all_tmp=respoints_all
            deallocate(respoints_all)
            allocate(respoints_all(2*nperp_max))
            respoints_all(1:nperp_max)=respoints_all_tmp
            deallocate(respoints_all_tmp)
            nperp_max=2*nperp_max
        endif
    endif
    respoints_all(icount)%nclasses=nclasses
    allocate(respoints_all(icount)%respoints_jp(nmodes,nclasses))
    respoints_all(icount)%respoints_jp=respoints_jp
    deallocate(respoints_jp)
    !print *,icount  !uncomment to see some life
    !
end subroutine get_matrix_res
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
subroutine resonant_torque
    !
    !
    use field_sub, only : psif
    use field_eq_mod, only : nrad,nzet,rad,zet,psi_sep,psi_axis
    use poicut_mod,        only : rmagaxis,zmagaxis,psimagaxis,psi_bou,rhopol_bou
    use global_invariants, only : dtau,toten,perpinv
    use poicut_mod,        only : Rbou_lfs,Zbou_lfs
    use get_matrix_mod,    only : iclass,delphi_max
    use form_classes_doublecount_mod, only : nclasses
    use orbit_dim_mod,     only : numbasef
    use resonance_mode_bounds_mod, only : resonant_delphi_bound
    use resint_mod,        only : nmodes,marr,narr,delint_mode,respoints_jp,respoints_all,nperp_max, &
        respoints_all_tmp,respoint,resline_unit,resline_diag_unit, &
        resline_unit_is_private,resline_diag_unit_is_private, &
        NCHAN,CHAN_NAME,channel_of, &
        ICH_TRAPPED,ICH_PASS_VPAR_POS,ICH_PASS_VPAR_NEG, &
        resfactor_unit,RESFACTOR_HEADER
    use sample_matrix_out_mod, only : nlagr,n1,n2,npoi,itermax,x,amat,icount,xbeg,xend,eps, &
        ind_hist,xarr,amat_arr
    use potato_input_mod,  only : nbox, unif_rho_pol, nenerg_input => nenerg, &
        thermen_max_input => thermen_max, &
        enkin_min_over_temp, monoenergetic_x, &
        adaptive_jperp, npoi_init, nlagr_sampling, &
        eps_sampling, itermax_sampling, profile_exit_absorb, write_resonance_factors
    use potato_profile_data_mod, only: profile_support_left
    use kinetic_energy_selection, only: energy_sample_count, total_energy_sample, &
        total_energy_measure
    use logging_mod,       only : tee_message
    !$ use omp_lib, only : omp_set_max_active_levels, omp_set_num_threads

    implicit none
    !
    integer :: nr,nz,ir,iz,i,k,iperp,nperp,ierr,nprof,ienerg,nenerg
    integer :: omp_threads_env_len
    integer :: nrespoints,unit1901,unit1902
    integer :: absorbed_count, resonance_count, box_absorbed_count
    double precision :: rbeg,hr,zbeg,hz,weight,psi,psipow
    double precision :: bmod,phi_elec,phi_elec_min,phi_elec_max
    double precision :: phi_elec_ref
    double precision :: toten_min,toten_max,thermen_max,toten_range
    double precision :: omdens,trapez_fac,perpinv_max
    double precision :: torque_int,torque_int_loc
    double precision :: xjperp,totxint,step_energ
    double precision :: time_beg,time_end
    double precision :: dens, temp, ddens, dtemp
    character(len=256) :: msg
    double precision, dimension(:), allocatable :: torque_int_modes
    double precision, dimension(:), allocatable :: torque_int_modes_loc
    double precision, dimension(:), allocatable :: sbox
    double precision, dimension(:), allocatable :: taubox
    double precision, dimension(:), allocatable :: torquebox
    double precision, dimension(:), allocatable :: torquebox_loc
! Same box counting, resolved by particle-type channel (see channel_of).
    double precision, dimension(:,:),   allocatable :: torquebox_chan
    double precision, dimension(:,:),   allocatable :: torquebox_chan_loc
    double precision, dimension(:,:,:), allocatable :: torquebox_chan_energy
    integer :: ichan
    double precision, dimension(:), allocatable :: torque_int_energy
    double precision, dimension(:,:), allocatable :: torque_int_modes_energy
    double precision, dimension(:,:), allocatable :: torquebox_energy
    ! Per-resonance-point box times, filled by the parallel time_in_box pass and
    ! consumed by the serial accumulate/write pass below.
    double precision, dimension(:,:), allocatable :: taubox_all
    ! Torque of each resonant orbit in the box of its canonical toroidal momentum
    ! psi^*, the label a drift-kinetic solution on psi^* surfaces carries.
    double precision, dimension(:), allocatable :: torquecan, torquecan_loc
    double precision, dimension(:,:), allocatable :: torquecan_energy
    double precision, dimension(:), allocatable :: torquecan_out_energy
    double precision :: psiast, torquecan_out, torquecan_out_loc
    integer :: ibox
    !
    external :: get_matrix_res
    !
    allocate(sbox(nbox), taubox(nbox), torquebox(nbox), torquebox_chan(nbox,NCHAN))
    !
    numbasef=0 !no extra integrals sampled, pure orbit integration
    call set_radial_boxes(nbox, unif_rho_pol, sbox)
    !
    ! Bound the class root search to the resonant range: |delphi_b| = 2*pi*|m/n|
    ! at a resonance, so nothing past max|m/n| can resonate. One |n|-step margin
    ! keeps the extreme-m root safely inside the trimmed domain.
    delphi_max=resonant_delphi_bound(marr,narr)
    write(msg, '(A,ES14.6)') &
        'class root search bounded to |delphi_b| <= ', delphi_max
    call tee_message(trim(msg))
    !
    ! Find minimum and maximum values of electrostatic potential in the computation domain:
    !
    call find_Phiminmax(phi_elec_min,phi_elec_max)
    !
    thermen_max=thermen_max_input
    !
    call denstemp_of_psi(psimagaxis, dens, temp, ddens, dtemp)
    call phielec_of_psi(psimagaxis,phi_elec_ref,dtemp)
    !
    thermen_max=thermen_max*temp !maximum kinetic energy in units of reference energy
    !
    ! Energy integration limits.  Preserve the default all-midpoint grid.
    ! An explicitly positive minimum instead starts
    ! above the maximum potential so every sampled orbit has at least the
    ! requested kinetic energy throughout the field domain.
    toten_max=thermen_max+phi_elec_max
    if(enkin_min_over_temp.gt.0.d0 .and. monoenergetic_x.le.0.d0) then
        toten_min=phi_elec_max+enkin_min_over_temp*temp
        if(toten_min.ge.toten_max) &
            error stop 'enkin_min_over_temp must be less than thermen_max'
    else
        toten_min=phi_elec_min
    endif
    toten_range=toten_max-toten_min
    !
    write(msg, '(A,ES14.6)') &
        'maximum kinetic energy = ', thermen_max
    call tee_message(trim(msg))
    write(msg, '(A,ES14.6)') &
        'minimum potential energy = ', phi_elec_min
    call tee_message(trim(msg))
    write(msg, '(A,ES14.6)') &
        'maximum potential energy = ', phi_elec_max
    call tee_message(trim(msg))
    write(msg, '(A,ES14.6)') &
        'minimum total energy = ', toten_min
    call tee_message(trim(msg))
    write(msg, '(A,ES14.6)') &
        'maximum total energy = ', toten_max
    call tee_message(trim(msg))
    !
    nenerg=energy_sample_count(monoenergetic_x,nenerg_input)
    !
    torque_int=0.d0
    allocate(torque_int_modes(nmodes))
    torque_int_modes=0.d0
    allocate(torque_int_energy(nenerg),torque_int_modes_energy(nmodes,nenerg), &
        torquebox_energy(nbox,nenerg),torquebox_chan_energy(nbox,NCHAN,nenerg))
    torque_int_energy=0.d0
    torque_int_modes_energy=0.d0
    torquebox_energy=0.d0
    torquebox_chan_energy=0.d0
    allocate(torquecan(nbox),torquecan_energy(nbox,nenerg),torquecan_out_energy(nenerg))
    torquecan_energy=0.d0
    torquecan_out_energy=0.d0
    !
    torquebox=0.d0
    torquebox_chan=0.d0
    !
    step_energ=total_energy_measure(monoenergetic_x,nenerg_input,toten_range,temp)
    !step_energ=0.22521463755624047d0
    !
    omp_threads_env_len=0
    !$ call get_environment_variable('OMP_NUM_THREADS',length=omp_threads_env_len)
    !$ if(omp_threads_env_len.eq.0) call omp_set_num_threads(16)
    !$ call omp_set_max_active_levels(1)
    !$omp parallel do default(shared) schedule(dynamic) &
    !$omp   private(perpinv_max,trapez_fac,nrespoints,i,k,iperp,ierr,nperp) &
    !$omp   private(time_beg,time_end,xjperp,torque_int_loc,msg,taubox_all) &
    !$omp   private(unit1901,unit1902,torque_int_modes_loc,torquebox_loc) &
    !$omp   private(absorbed_count,resonance_count,box_absorbed_count) &
    !$omp   private(torquebox_chan_loc,ichan) &
    !$omp   private(torquecan_loc,torquecan_out_loc,psiast,ibox) &
    !$omp   copyin(dtau)
    ! Cell 1 is an interior thermal midpoint, or the sole fixed-energy sample.
    do ienerg=1,nenerg
        toten=total_energy_sample(monoenergetic_x,ienerg,nenerg_input, &
            toten_min,toten_range,temp,phi_elec_ref)
        absorbed_count=0
        resonance_count=0
        box_absorbed_count=0
        ! size of result matrix in get_matrix_res:
        n1=nmodes
        n2=1
        ! Set adaptive sampling parameters from input:
        nlagr=nlagr_sampling
        eps=eps_sampling
        itermax=itermax_sampling
        if(allocated(delint_mode)) deallocate(delint_mode)
        allocate(delint_mode(nmodes))
        allocate(torque_int_modes_loc(nmodes),torquebox_loc(nbox), &
            torquebox_chan_loc(nbox,NCHAN))
        torque_int_modes_loc=0.d0
        torquebox_loc=0.d0
        torquebox_chan_loc=0.d0
        allocate(torquecan_loc(nbox))
        torquecan_loc=0.d0
        torquecan_out_loc=0.d0
        resline_unit_is_private=.true.
        resline_diag_unit_is_private=.true.
        call open_energy_outputs(ienerg,adaptive_jperp,unit1901,unit1902)
        !toten =   -3.1211921097605737d0
        write(msg, '(A,ES22.14)') 'toten = ', toten
        call tee_message(trim(msg))
        !
        call cpu_time(time_beg)
        !
        ! find maximum possible value of J_perp for given total energy:
        !
        call find_Jperpmax(perpinv_max)
        !
        if(adaptive_jperp) then
            !
            ! New, adaptive integration:
            !
            nperp_max=0 !initial size of respoints_all(nperp_max) - will be increased by sample_matrix_out
            xbeg=0.d0 !lower integration limit over normalized J_perp
            xend=perpinv_max*0.9999d0 !upper integration limit over normalized J_perp
            npoi=npoi_init !initial equidistant grid size over J_perp
            icount=0 !initialize the counter of resonant points
            !
            ! Generate J_perp grid with function values:
            !
            call sample_matrix_out(get_matrix_res,ierr)
            !
            allocate(respoints_all_tmp(npoi))
            !
            ! reorder J_perp points to the increasing sequence:
            do i=1,npoi
                respoints_all_tmp(i)=respoints_all(ind_hist(i))
            enddo
            !
            deallocate(respoints_all)
            allocate(respoints_all(npoi))
            respoints_all=respoints_all_tmp
            deallocate(respoints_all_tmp)
            !
            ! count the number of resonant points and update their weights in accordance
            ! with trapezoidal integration rule over J_perp:
            nrespoints=0
            do iperp=1,npoi
                if(iperp.eq.1) then
                    trapez_fac=0.5d0*(xarr(2)-xarr(1))
                elseif(iperp.eq.npoi) then
                    trapez_fac=0.5d0*(xarr(npoi)-xarr(npoi-1))
                else
                    trapez_fac=0.5d0*(xarr(iperp+1)-xarr(iperp-1))
                endif
                do iclass=1,respoints_all(iperp)%nclasses
                    do i=1,nmodes
                        if(respoints_all(iperp)%respoints_jp(i,iclass)%nrespoi.gt.0) then
                            respoints_all(iperp)%respoints_jp(i,iclass)%w_res = &
                                respoints_all(iperp)%respoints_jp(i,iclass)%w_res*trapez_fac
                            nrespoints=nrespoints &
                                +respoints_all(iperp)%respoints_jp(i,iclass)%nrespoi
                        endif
                    enddo
                enddo
            enddo
            !
            call count_profile_absorptions(npoi, absorbed_count, resonance_count)
            allocate(respoint(nrespoints))
            !
            ! extract separate resonant points and update their weight in accorance with
            ! integration over total energy:
            nrespoints=0
            do iperp=1,npoi
                do iclass=1,respoints_all(iperp)%nclasses
                    do i=1,nmodes
                        do k=1,respoints_all(iperp)%respoints_jp(i,iclass)%nrespoi
                            nrespoints=nrespoints+1
                            respoint(nrespoints)%toten_res                             &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%toten_res
                            respoint(nrespoints)%perpinv_res                           &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%perpinv_res
                            respoint(nrespoints)%w_res                                 &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%w_res(k)    &
                                *step_energ
                            respoint(nrespoints)%z_res &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%z_res(:,k)
                            respoint(nrespoints)%taub &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%taub(k)
                            respoint(nrespoints)%ifuntype_res &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%ifuntype_res
                            respoint(nrespoints)%sigma_res &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%sigma_res
                            respoint(nrespoints)%trapped_res &
                                =respoints_all(iperp)%respoints_jp(i,iclass)%trapped_res
                        enddo
                    enddo
                enddo
            enddo
            !
            ! Computation of the integral torque:
            torque_int_loc=0.d0
            !
            ! Box counter (time_in_box) integrates each resonant orbit through the radial
            ! boxes via dvode -- the dominant per-point cost.  Points are independent and
            ! dvode_f90_m is threadprivate/thread-safe, so run them in parallel into the
            ! per-point taubox_all.  z_res(1:5) is the orbit start at the Poincare cut.
            allocate(taubox_all(nbox,nrespoints))
            !$omp parallel do default(shared) private(i) schedule(dynamic) &
            !$omp   reduction(+:box_absorbed_count)
            do i=1,nrespoints
                if(respoint(i)%w_res.eq.0.d0) then
                    ! Zero-weight (SOL / unintegrable) point: no torque to deposit,
                    ! and its orbit is the expensive one to trace.  Skip it.
                    taubox_all(:,i)=0.d0
                else
                    call time_in_box(respoint(i)%z_res(1:5), nbox, sbox, &
                        respoint(i)%taub, taubox_all(:,i))
                    if (profile_support_left) box_absorbed_count=box_absorbed_count+1
                endif
            enddo
            !$omp end parallel do
            !
            ! Serial accumulate/write pass: torque_int_loc is a running prefix sum written
            ! per row to fort.1901, so it stays serial and in order; torquebox sums the
            ! per-point box times.  Width of the energy interval is already in the weight.
            do i=1,nrespoints
                torque_int_loc=torque_int_loc+respoint(i)%w_res
                write(unit1901,*) respoint(i)%toten_res, &
                    respoint(i)%perpinv_res, &
                    torque_int_loc
                if(respoint(i)%w_res.ne.0.d0 .and. respoint(i)%taub.gt.0.d0) then
                    torquebox_loc=torquebox_loc &
                        +respoint(i)%w_res*taubox_all(:,i)/respoint(i)%taub
                    ichan=channel_of(respoint(i)%trapped_res, &
                                     respoint(i)%sigma_res)
                    torquebox_chan_loc(:,ichan)=torquebox_chan_loc(:,ichan) &
                        +respoint(i)%w_res*taubox_all(:,i)/respoint(i)%taub
                    call get_tormom(respoint(i)%z_res,psiast)
                    call canonical_box(psiast,psi_axis,psi_sep,nbox,sbox,ibox)
                    if(ibox.gt.0) then
                        torquecan_loc(ibox)=torquecan_loc(ibox)+respoint(i)%w_res
                    else
                        torquecan_out_loc=torquecan_out_loc+respoint(i)%w_res
                    endif
                endif
            enddo
            deallocate(taubox_all)
            write(unit1901,*) ' '
            !
            deallocate(respoint)
            write(msg, '(A,I0)') &
                'number of J_perp points = ', npoi
            call tee_message(trim(msg))
            !
            ! Sum up contributions of energy levels:
            torque_int_energy(ienerg)=torque_int_loc
            torquebox_energy(:,ienerg)=torquebox_loc
            torquebox_chan_energy(:,:,ienerg)=torquebox_chan_loc
            torquecan_energy(:,ienerg)=torquecan_loc
            torquecan_out_energy(ienerg)=torquecan_out_loc
            write(msg, '(A,ES22.14)') &
                'method 1, torque_int_loc = ', torque_int_loc
            call tee_message(trim(msg))
            !
            ! Alternative computation via sampling matrix. Here distribution over resonances is also computed:
            do i=1,npoi
                !        write(10000,*) xarr(i),amat_arr(:,1,i)
                if(i.eq.1) then
                    torque_int_loc=0.d0
                else
                    torque_int_loc=torque_int_loc &
                        +0.5d0*(sum(amat_arr(:,1,i))+sum(amat_arr(:,1,i-1))) &
                        *(xarr(i)-xarr(i-1))*step_energ
                    torque_int_modes_loc=torque_int_modes_loc &
                        +0.5d0*(amat_arr(:,1,i)+amat_arr(:,1,i-1)) &
                        *(xarr(i)-xarr(i-1))*step_energ
                endif
                write(unit1902,*) xarr(i),torque_int_loc,torque_int_modes_loc
            enddo
            torque_int_modes_energy(:,ienerg)=torque_int_modes_loc
            write(unit1902,*) ' '
            write(msg, '(A,ES22.14)') &
                'method 2, torque_int_loc = ', torque_int_loc
            call tee_message(trim(msg))
            !
        else
            !
            ! Old, non-adaptive integration:
            ! Not prepared for box counting, use for testing only.
            torque_int_loc=0.d0
            nperp=2500 !5000 !100    !size of the integration grid over normalized J_perp
            if(.not.allocated(amat)) allocate(amat(n1,n2))
            icount=0
            nperp_max=0
            do iperp=1,nperp
                if(iperp.eq.nperp) then
                    trapez_fac=0.5d0
                else
                    trapez_fac=1.d0
                endif
                xjperp=dble(iperp)/dble(nperp)
                trapez_fac=trapez_fac*2.d0*xjperp/dble(nperp)
                x=perpinv_max*(1.d0-xjperp**2)
                !
                call get_matrix_res
                !
                torque_int_loc=torque_int_loc &
                    +perpinv_max*trapez_fac*sum(amat(:,1))*step_energ
                torque_int_modes_loc=torque_int_modes_loc &
                    +perpinv_max*trapez_fac*amat(:,1)*step_energ
                ! Subintegrand of dimensional integral over energy for a total torque as function of J_perp:
                write(unit1902,*) perpinv,torque_int_loc,torque_int_modes_loc
                write(msg, '(A,I0,A,I0,A,I0,A,I0)') &
                    'perpinv:', iperp, '/', nperp, &
                    ' toten:', ienerg, '/', nenerg
                call tee_message(trim(msg))
            enddo
            call count_profile_absorptions(icount, absorbed_count, resonance_count)
            torque_int_energy(ienerg)=torque_int_loc
            torque_int_modes_energy(:,ienerg)=torque_int_modes_loc
        endif
        if (profile_exit_absorb) then
            write(msg, '(A,I0,A,I0,A,I0,A,I0)') &
                'profile absorption energy=', ienerg, ' absorbed=', absorbed_count, &
                ' total=', resonance_count, ' box_trace_absorbed=', box_absorbed_count
            call tee_message(trim(msg))
        endif
        !
        call cpu_time(time_end)
        write(msg, '(A,I0,A,I0,A,F10.2,A)') &
            ' toten:', ienerg, '/', nenerg, &
            ' cpu time = ', time_end-time_beg, ' sec'
        call tee_message(trim(msg))
        !
        close(resline_unit)
        close(resline_diag_unit)
        if(write_resonance_factors) close(resfactor_unit)
        if(adaptive_jperp) close(unit1901)
        close(unit1902)
        deallocate(torque_int_modes_loc,torquebox_loc,torquebox_chan_loc,torquecan_loc)
        !
    enddo
    !$omp end parallel do
    !
    torque_int=0.d0
    torque_int_modes=0.d0
    torquebox=0.d0
    torquebox_chan=0.d0
    do ienerg=1,nenerg
        torque_int=torque_int+torque_int_energy(ienerg)
        torque_int_modes=torque_int_modes+torque_int_modes_energy(:,ienerg)
        torquebox=torquebox+torquebox_energy(:,ienerg)
        torquebox_chan=torquebox_chan+torquebox_chan_energy(:,:,ienerg)
    enddo
    torquecan=sum(torquecan_energy,2)
    torquecan_out=sum(torquecan_out_energy)
    !
    call merge_energy_files('fort.31415.energy.', 'fort.31415', nenerg)
    call merge_energy_files('fort.31415.diagnostics.energy.', &
        'fort.31415.diagnostics', nenerg)
    if(write_resonance_factors) &
        call merge_energy_files('resonance_factors.dat.energy.', &
            'resonance_factors.dat', nenerg)
    if(adaptive_jperp) then
        call merge_energy_files('subint_ofH0int_104_vsJperp_fromresp.dat.energy.', &
            'subint_ofH0int_104_vsJperp_fromresp.dat', nenerg)
        call merge_jperp_files('subint_ofH0int_104_vsJperp_adapt.dat.energy.', &
            'subint_ofH0int_104_vsJperp_adapt.dat', nenerg, .false.)
    else
        call merge_jperp_files('subint_ofH0int_104_vsJperp_equi.dat.energy.', &
            'subint_ofH0int_104_vsJperp_equi.dat', nenerg, .true.)
    endif
    !
    ! Integral torque:
    write(msg, '(A,ES22.14)') &
        'resonant torque  = ', torque_int
    call tee_message(trim(msg))
    open(1,file='integral_torque.dat')
    write(1,*) torque_int
    close(1)
    !
    !Write box-counted integral torque:
    if(adaptive_jperp) then
        open(1,file='boxcounted_torque.dat')
        write(1,*) torquebox(1), 0d0, sbox(1)
        do i=2,nbox
            write(1,*) torquebox(i), sbox(i-1), sbox(i)
        enddo
        close(1)
        !
        ! Same box counting split by particle type.  Trapped orbits reverse v_par
        ! and are double-counted across both sigma class sets, so their two halves
        ! are summed into one channel instead of being split by sigma.
        open(1,file='boxcounted_torque_channels.dat')
        write(1,'(A)') '# s_lo s_hi '//trim(CHAN_NAME(ICH_TRAPPED))//' '// &
            trim(CHAN_NAME(ICH_PASS_VPAR_POS))//' '// &
            trim(CHAN_NAME(ICH_PASS_VPAR_NEG))//' total'
        write(1,*) 0d0, sbox(1), torquebox_chan(1,:), torquebox(1)
        do i=2,nbox
            write(1,*) sbox(i-1), sbox(i), torquebox_chan(i,:), torquebox(i)
        enddo
        close(1)
        open(1,file='boxcounted_torque_canonical.dat')
        write(1,'(A)') '# s_lo s_hi torque of the orbits with psi^* in the box'
        write(1,*) 0d0, sbox(1), torquecan(1)
        do i=2,nbox
            write(1,*) sbox(i-1), sbox(i), torquecan(i)
        enddo
        write(1,'(A,ES24.15E3)') '# psi^* outside all boxes: ', torquecan_out
        close(1)
        do ichan=1,NCHAN
            write(msg, '(A,A,A,ES22.14)') '  channel ', &
                trim(CHAN_NAME(ichan)), ' torque = ', sum(torquebox_chan(:,ichan))
            call tee_message(trim(msg))
        enddo
    endif
    !
contains
    !
    subroutine count_profile_absorptions(points, absorbed, total)
        integer, intent(in) :: points
        integer, intent(out) :: absorbed, total
        integer :: jp, cls, mode

        ! Count retained grid resonances, not adaptive trial evaluations. Each
        ! energy worker owns respoints_all, including the non-adaptive path.
        absorbed=0
        total=0
        do jp=1,points
            do cls=1,respoints_all(jp)%nclasses
                do mode=1,nmodes
                    absorbed=absorbed &
                        +respoints_all(jp)%respoints_jp(mode,cls)%nprofile_absorbed
                    total=total+respoints_all(jp)%respoints_jp(mode,cls)%nrespoi
                enddo
            enddo
        enddo
    end subroutine count_profile_absorptions
    !
    subroutine energy_path(prefix, idx, path)
        !
        implicit none
        !
        character(len=*), intent(in) :: prefix
        integer, intent(in) :: idx
        character(len=*), intent(out) :: path
        !
        write(path,'(A,I6.6)') trim(prefix), idx
        !
    end subroutine energy_path
    !
    subroutine open_energy_outputs(idx, adaptive, unit_fromresp, unit_jperp)
        !
        implicit none
        !
        integer, intent(in) :: idx
        logical, intent(in) :: adaptive
        integer, intent(out) :: unit_fromresp, unit_jperp
        character(len=256) :: path
        !
        call energy_path('fort.31415.energy.', idx, path)
        open(newunit=resline_unit,file=trim(path),status='replace',action='write')
        call energy_path('fort.31415.diagnostics.energy.', idx, path)
        open(newunit=resline_diag_unit,file=trim(path),status='replace',action='write')
        write(resline_diag_unit,'(A)') &
            '# toten perpinv psiast m n Rst Zst psif psiast_minus_psif x iclass taub delphi p lambda bmod phi_elec'
        !
        unit_fromresp=-1
        if(adaptive) then
            call energy_path('subint_ofH0int_104_vsJperp_fromresp.dat.energy.', idx, path)
            open(newunit=unit_fromresp,file=trim(path),status='replace',action='write')
            call energy_path('subint_ofH0int_104_vsJperp_adapt.dat.energy.', idx, path)
        else
            call energy_path('subint_ofH0int_104_vsJperp_equi.dat.energy.', idx, path)
        endif
        open(newunit=unit_jperp,file=trim(path),status='replace',action='write')
        !
        if(write_resonance_factors) then
            call energy_path('resonance_factors.dat.energy.', idx, path)
            open(newunit=resfactor_unit,file=trim(path),status='replace',action='write')
            if(idx.eq.1) write(resfactor_unit,'(A)') RESFACTOR_HEADER
        endif
        !
    end subroutine open_energy_outputs
    !
    subroutine merge_energy_files(prefix, final_name, count)
        !
        implicit none
        !
        character(len=*), intent(in) :: prefix, final_name
        integer, intent(in) :: count
        character(len=4096) :: line
        character(len=256) :: path
        integer :: idx,io,in_unit,out_unit
        !
        open(newunit=out_unit,file=trim(final_name),status='replace',action='write')
        do idx=1,count
            call energy_path(prefix,idx,path)
            open(newunit=in_unit,file=trim(path),status='old',action='read',iostat=io)
            if(io.ne.0) then
                call tee_message('missing energy output: '//trim(path))
                stop
            endif
            do
                read(in_unit,'(A)',iostat=io) line
                if(io.ne.0) exit
                write(out_unit,'(A)') trim(line)
            enddo
            close(in_unit,status='delete')
        enddo
        close(out_unit)
        !
    end subroutine merge_energy_files
    !
    subroutine merge_jperp_files(prefix, final_name, count, prefix_scalar)
        !
        implicit none
        !
        character(len=*), intent(in) :: prefix, final_name
        integer, intent(in) :: count
        logical, intent(in) :: prefix_scalar
        character(len=4096) :: line
        character(len=256) :: path
        integer :: idx,io,in_unit,out_unit
        double precision :: scalar_prefix
        double precision, dimension(:), allocatable :: mode_prefix,vals
        !
        allocate(mode_prefix(nmodes),vals(nmodes+2))
        mode_prefix=0.d0
        scalar_prefix=0.d0
        open(newunit=out_unit,file=trim(final_name),status='replace',action='write')
        do idx=1,count
            call energy_path(prefix,idx,path)
            open(newunit=in_unit,file=trim(path),status='old',action='read',iostat=io)
            if(io.ne.0) then
                call tee_message('missing energy output: '//trim(path))
                stop
            endif
            do
                read(in_unit,'(A)',iostat=io) line
                if(io.ne.0) exit
                if(len_trim(line).eq.0) then
                    write(out_unit,*) ' '
                else
                    read(line,*) vals
                    if(prefix_scalar) vals(2)=vals(2)+scalar_prefix
                    vals(3:nmodes+2)=vals(3:nmodes+2)+mode_prefix
                    write(out_unit,*) vals
                endif
            enddo
            close(in_unit,status='delete')
            scalar_prefix=scalar_prefix+torque_int_energy(idx)
            mode_prefix=mode_prefix+torque_int_modes_energy(:,idx)
        enddo
        close(out_unit)
        deallocate(mode_prefix,vals)
        !
    end subroutine merge_jperp_files
    !
end subroutine resonant_torque
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!
