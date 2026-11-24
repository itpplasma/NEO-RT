program test_nonlinear_resonance_response
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_exceptions, only: ieee_divide_by_zero, &
        ieee_get_flag, ieee_set_flag
    use driftorbit, only: epsmn, nonlin
    use neort_lib, only: config_t, transport_data_t, neort_compute_at_s, &
        neort_init, neort_prepare_splines
    implicit none

    real(dp), parameter :: surface = 0.15_dp, weak = 1.0e-7_dp, strong = 0.012_dp
    real(dp) :: linear_weak, linear_strong, nonlinear_weak, nonlinear_strong
    real(dp) :: zero_torque
    logical :: divided_by_zero
    type(config_t) :: config

    ! One trapped bounce-precession resonance in the circular field at E/T_i=4.
    config = config_t(s=surface, qs=1.0_dp, ms=2.014_dp, vth=4.0e7_dp, mph=3, &
                      comptorque=.true., magdrift=.true., nopassing=.true., &
                      noshear=.true., nonlin=.true., efac=0.0_dp, inp_swi=8, &
                      mth_max_abs=0, vsteps=1, monoenergetic_x=4.0_dp)
    call neort_init(config, "in_file")
    call neort_prepare_splines("../base/plasma.in", "../profile.in")

    linear_weak = trapped_torque(weak, .false.)
    linear_strong = trapped_torque(strong, .false.)
    nonlinear_weak = trapped_torque(weak, .true.)
    nonlinear_strong = trapped_torque(strong, .true.)
    if (.not. (linear_weak > 0.0_dp)) error stop "expected a positive trapped torque"

    call assert_close("quadratic response", &
        linear_strong/linear_weak*(weak/strong)**2, 1.0_dp, 1.0e-7_dp)
    call assert_close("weak perturbation", nonlinear_weak/linear_weak, &
        1.0_dp, 1.0e-7_dp)
    call assert_close("finite attenuation", nonlinear_strong/linear_strong, &
        0.763_dp, 0.02_dp)

    call ieee_set_flag(ieee_divide_by_zero, .false.)
    zero_torque = trapped_torque(0.0_dp, .true.)
    call ieee_get_flag(ieee_divide_by_zero, divided_by_zero)
    if (divided_by_zero) error stop "zero ripple caused division by zero"
    call assert_close("zero torque", zero_torque, 0.0_dp, 0.0_dp)

contains

    real(dp) function trapped_torque(amplitude, attenuate)
        real(dp), intent(in) :: amplitude
        logical, intent(in) :: attenuate
        type(transport_data_t) :: result

        epsmn = amplitude
        nonlin = attenuate
        call neort_compute_at_s(surface, result)
        trapped_torque = result%torque%Tt
    end function trapped_torque

    subroutine assert_close(label, actual, expected, tolerance)
        character(*), intent(in) :: label
        real(dp), intent(in) :: actual, expected, tolerance

        if (.not. (abs(actual - expected) <= tolerance)) then
            print *, label, ": actual, expected, tolerance:"
            print *, actual, expected, tolerance
            error stop "unexpected trapped response"
        end if
    end subroutine assert_close
end program test_nonlinear_resonance_response
