!> LFP half-cell model: Li foil | separator | porous LiFePO4 cathode.
!>
!> A self-contained program: edit the input file, run, and it writes Time_Voltage.txt.
!> The equations are described in docs/model.md; parameters in docs/parameters.md.
!> The linear block system of each time step is solved with bandsolver (Newman's BAND).
!>
!>   usage:  lfp_f [input.nml]        (default input file: lfp.nml)
!>
!> mode = 'faithful' reproduces the original research code, including the defects
!> listed in docs/deviations.md; mode = 'corrected' applies the fixes.
!>
!> SPDX-License-Identifier: BSD-3-Clause
program lfp
    use, intrinsic :: iso_fortran_env, only: dp => real64, sp => real32, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use bandsolver_kernel, only: band_solve, BAND_OK, PIVOT_LEGACY
    use bandsolver_factor, only: band_factorization, band_factor, band_factor_solve
    implicit none

    integer, parameter :: NV = 4                  ! unknowns per node
    integer, parameter :: IC = 1, IP1 = 2, IP2 = 3, ICS = 4

    ! ---------------- parameters (defaults = original research code) ----------------
    real(dp) :: L_cath_um = 24.0_dp, L_sep = 25.0e-4_dp     ! cathode thickness in um (L_cath = L_cath_um*1e-4 cm)
    integer  :: nj = 101, sep_node = 22
    integer  :: nj_crystal = 21                    ! crystal model: nodes across a crystal (center and surface included)
    character(len=16) :: particle_model = 'uniform'   ! corrected mode: 'uniform' particles or 'crystal' (solid diffusion)
    character(len=16) :: crystal_shape = 'sphere'     ! crystal model: 'sphere', 'cylinder' or 'slab'
    real(dp) :: D_c = 8.0e-14_dp                   ! crystal model: solid diffusivity [cm2/s]
    integer  :: nja = 21                           ! agglomerate model: nodes along an agglomerate radius
    real(dp) :: R_agg = 5.0e-4_dp, eps_agg = 0.2_dp   ! agglomerate model: radius [cm] and porosity
    real(dp) :: tau_agg = -1.0_dp, sigma_agg = -1.0_dp   ! agglomerate pores' tortuosity, solid conductivity (<= 0: derived)
    real(dp) :: eps = 0.5_dp, eps_AM = 0.8_dp, eps_sep = 0.39_dp, tau_sep = 4.0_dp, bruggeman = -0.5_dp
    real(dp) :: f_AM = 0.8_dp          ! corrected mode: active fraction of the solid phase (D-9)
    real(dp) :: D = 2.0e-6_dp, t_plus = 0.25_dp, c_bulk = 1.0e-3_dp, z_plus = 1.0_dp, z_minus = -1.0_dp
    real(dp) :: sigma = 3.0e-3_dp, M = 125.759_dp, rho = 3.6_dp, Q_th = 0.170_dp, R_p = 200.0e-7_dp
    real(dp) :: k_rxn = -1.0_dp                    ! < 0: use the default for the chosen mode
    real(dp) :: alpha_a = 0.5_dp, alpha_c = 0.5_dp, k_Li = 1.0e-6_dp, c_Li_ref = 1.0e-3_dp
    real(dp) :: R = 8.314_dp, T = 298.0_dp, F = 96485.0_dp
    real(dp) :: C_rate = 1.0_dp, phi1_init = 3.6_dp, phi2_init = 0.0_dp, cs_init = 1.0e-5_dp
    real(dp) :: t_max = 36000.0_dp
    integer  :: n_steps = 36000
    real(dp) :: V_min = 2.5_dp, V_max = 4.2_dp        ! corrected-mode cutoffs (D-3)
    real(dp) :: fd_step = 1.0e-6_dp
    real(dp) :: newton_tol = 1.0e-10_dp                ! corrected-mode Newton tolerance (D-7)
    integer  :: newton_max_iter = 25
    character(len=16)  :: dt_mode = 'fixed'            ! corrected mode: 'fixed' or 'adaptive' (docs/protocol.md)
    real(dp) :: rtol = 1.0e-4_dp, atol = 1.0e-4_dp     ! adaptive: local error tolerances on the state
    real(dp) :: dt_min = 1.0e-6_dp, dt_max = 0.0_dp    ! [s] adaptive: step bounds (dt_max = 0: write_interval)
    character(len=16)  :: mode = 'faithful'
    character(len=2048) :: steps = ''                  ! corrected-mode protocol (docs/protocol.md)
    integer  :: cycles = 1
    real(dp) :: write_interval = 18.0_dp               ! [s], corrected mode
    character(len=256) :: file = 'Time_Voltage.txt'
    character(len=512) :: restart_read = '', restart_write = ''   ! corrected mode: restart files (#23)
    character(len=1024) :: columns = ''                ! corrected mode: time-series columns ('' = all; #22)
    character(len=512) :: profile_file = ''            ! corrected mode: profiles against x ('' = none)
    character(len=1024) :: profile_vars = '', profile_times = ''   ! their variables ('' = all) and times [s]
    integer  :: profile_every = 0                      ! a profile with every N-th output row (0: none)

    namelist /cell/ L_cath_um, L_sep, nj, sep_node, eps, eps_AM, f_AM, eps_sep, tau_sep, bruggeman, nj_crystal
    real(dp) :: kappa_bg = 1.0e-8_dp                   ! corrected: background (solvent) ionic conductivity [S/cm]
    character(len=512) :: electrolyte_file = ''        ! corrected: table of D, kappa, t+, thermodynamic factor ('' = D, t_plus)
    namelist /electrolyte/ D, t_plus, c_bulk, z_plus, z_minus, kappa_bg, electrolyte_file
    namelist /active/ sigma, M, rho, Q_th, R_p, k_rxn, alpha_a, alpha_c, k_Li, c_Li_ref, &
                      particle_model, crystal_shape, D_c
    namelist /constants/ R, T, F
    namelist /operation/ C_rate, phi1_init, phi2_init, cs_init, t_max, n_steps, V_min, V_max
    namelist /numerics/ fd_step, newton_tol, newton_max_iter, mode, dt_mode, rtol, atol, dt_min, dt_max
    namelist /agglomerate/ nja, R_agg, eps_agg, tau_agg, sigma_agg
    namelist /protocol/ steps, cycles
    namelist /output/ file, write_interval, restart_read, restart_write, columns, profile_file, profile_vars, &
        profile_every, profile_times

    ! ---------------- derived quantities and mode switches ----------------
    logical  :: faithful
    real(dp) :: lit36, ocp_c(7), spec_a, tortuosity, i_spec, i_app, eps_sep_face, phi1_sign
    logical  :: full_current
    real(dp) :: dcat_s, dan_s, ucat_s, uan_s, dcat_c, dan_c, ucat_c, uan_c
    real(dp) :: dplus, dminus                        ! ion diffusivities (corrected mode)
    ! electrolyte table (docs/model.md section 14): ln c, the values D, kappa/c, t+, chi and their PCHIP slopes
    logical  :: tabulated = .false.
    integer  :: nt = 0
    real(dp), allocatable :: tb_x(:), tb_y(:,:), tb_m(:,:)
    real(dp) :: tb_top = 0.0_dp, c_top = 0.0_dp      ! last row's c; highest c in the output rows [mol/cm3]
    real(dp) :: L_cath                   ! cathode thickness [cm], from L_cath_um as in the original (24 * 1.0d-4)
    real(dp) :: mass_area, i_1C, vf_AM   ! vf_AM: active volume fraction (eps_AM or f_AM*(1-eps))

    ! ---------------- protocol (corrected mode) ----------------
    integer, parameter :: K_CC = 1, K_CV = 2, K_REST = 3
    integer :: nstep
    integer, allocatable :: skind(:)
    real(dp), allocatable :: sC(:), sV(:), sT(:), sVmin(:), sVmax(:), sImin(:)   ! sT, sImin < 0: unset

    ! ---------------- mesh and state ----------------
    integer :: s                                  ! interface node index (1-based = sep_node)
    real(dp), allocatable :: dx(:), aW(:), aE(:), bW(:), bE(:)
    real(dp), allocatable :: c(:,:), dc(:,:), A(:,:,:), B(:,:,:), Dm(:,:,:), G(:,:)

    ! ---------------- crystal model (corrected mode; docs/model.md section 12) ----------------
    logical  :: crystal                           ! particle_model = 'crystal'
    integer  :: nl                                ! crystals: one per cathode volume, electrode nodes s+1 .. nj-1
    real(dp) :: xtal_h, xtal_AR, a_x              ! crystal mesh step, surface area R_p**k, crystal area per volume
    real(dp), allocatable :: xtal_V(:), xtal_A(:) ! node volumes and face areas (vertex-centred)
    real(dp), allocatable :: xc(:,:)              ! crystal log-odds (nxc, nl); the agglomerates' unknowns (NV*nja, nl)
    integer  :: nxc                               ! rows of xc: nj_crystal (crystals) or NV*nja (agglomerates)

    ! ---------------- agglomerate model (corrected mode; docs/model.md section 13) ----------------
    logical  :: agglom                            ! particle_model = 'agglomerate'
    real(dp) :: ag_ax, ag_v, ag_s                 ! crystal area per agglomerate volume; agglomerate volume fraction
                                                  ! and agglomerate surface per electrode volume
    real(dp), allocatable :: ag_r(:), ag_dr(:), ag_dV(:), ag_area(:), ag_g(:), ag_gs(:)   ! radial grid
    real(dp), allocatable :: cag(:,:,:), ag_A(:,:,:), ag_B(:,:,:), ag_D(:,:,:), ag_rhs(:,:)  ! working state, blocks

    ! ---------------- time loop ----------------
    integer  :: ounit, nsolve
    ! configurable output (#22): chosen columns, profile variables and schedule, node positions [cm]
    character(len=16), parameter :: col_names(13) = [character(len=16) :: 'Time', 'Voltage', 'Equivalence', &
        'Anode_Eta', 'anode_exchange_c', 'Edge_c0', 'Current', 'Step', 'Li_Nernst', 'Th_surf_sep', 'Th_mean_sep', &
        'Th_surf_col', 'Th_mean_col']
    character(len=16), parameter :: col_units(13) = [character(len=16) :: 'hours', 'Volts', 'electron_equivs', &
        'mV', 'mA/cm2', 'mol/cm3', 'mA/cm2', '#', 'mV', '-', '-', '-', '-']
    logical  :: use_columns = .false., col_keep(13) = .false., pv_on(5) = .false.
    integer  :: pfu = 0, n_rows = 0, last_prof = -1, npt = 0, ipt = 1
    real(dp), allocatable :: ptimes(:), xpos(:)
    logical  :: restarted = .false.               ! the run continues from restart_read
    real(dp) :: I_restart = 0.0_dp                ! the restart's last current (a constant-voltage first step)
    real(dp) :: time, dt, mAhg
    character(len=1) :: state
    character(len=64) :: exit_reason
    character(len=256) :: input_file

    ! ---------------- read input ----------------
    input_file = 'lfp.nml'
    if (command_argument_count() >= 1) call get_command_argument(1, input_file)
    call read_input(trim(input_file))
    call validate()
    call setup()

    open(newunit=ounit, file=trim(file), status='replace', action='write')

    call initial_state()
    call check_mode()
    if (faithful) then
        call run_faithful()
    else
        call run_corrected()
    end if

    close(ounit)
    write(*,'(A,G0,A,I0,A)') trim(mode)//' run, C-rate ', C_rate, ': exit '//trim(exit_reason)//' after ', &
        nsolve, ' steps; wrote '//trim(file)

contains

    ! =============================== setting up and running ===============================
    subroutine initial_state()
        !! The state at time 0, and the work arrays of its linear system.
        integer :: il, ia
        allocate(c(NV,nj), dc(NV,nj), A(NV,NV,nj), B(NV,NV,nj), Dm(NV,NV,nj), G(NV,nj))
        allocate(xc(nxc, nl))
        xc = log((cs_init/cs_max())/(1.0_dp - cs_init/cs_max()))
        if (agglom) then                           ! the agglomerates: u = 0, phi1, phi2, the crystals' log-odds
            do il = 1, nl
                do ia = 1, nja
                    xc(NV*(ia-1) + IC, il) = 0.0_dp
                    xc(NV*(ia-1) + IP1, il) = phi1_init
                    xc(NV*(ia-1) + IP2, il) = phi2_init
                end do
            end do
        end if
        c(IC,:) = c_bulk
        c(IP1,:) = phi1_init
        c(IP2,:) = phi2_init
        c(ICS,:) = cs_init
        if (.not. faithful) then                   ! corrected mode: u = ln(c/c_bulk) and the particles' log-odds
            c(IC,:) = 0.0_dp
            c(ICS,:) = log((cs_init/cs_max())/(1.0_dp - cs_init/cs_max()))
        end if
        dc = 0.0_dp
        nsolve = 0
        time = 0.0_dp
        mAhg = 0.0_dp
        dt = t_max/real(n_steps, dp)
        exit_reason = 'max_steps'
    end subroutine initial_state

    subroutine check_mode()
        !! Stop on inputs that faithful mode would ignore.
        if (faithful .and. (len_trim(restart_read) > 0 .or. len_trim(restart_write) > 0)) then
            write(error_unit,'(A)') 'restart files need mode=''corrected'''
            error stop 2
        end if
        if (faithful .and. len_trim(electrolyte_file) > 0) then
            write(error_unit,'(A)') 'electrolyte_file needs mode=''corrected'''
            error stop 2
        end if
        if (faithful .and. (len_trim(columns) > 0 .or. len_trim(profile_file) > 0)) then
            write(error_unit,'(A)') 'columns and profiles need mode=''corrected'''
            error stop 2
        end if
    end subroutine check_mode

    subroutine run_corrected()
        !! The protocol, from the initial state or a restart file, with its output.
        call parse_protocol()
        if (len_trim(restart_read) > 0) call read_restart(trim(restart_read))
        call output_setup()
        call run_protocol()
        call output_finish()
        if (tabulated .and. c_top > tb_top) write(error_unit,'(A,ES9.3,A,ES9.3,A)') &
            'warning: the electrolyte concentration reached ', c_top, ' mol/cm3, above the last row of '// &
            trim(electrolyte_file)//' (', tb_top, '): its last values were used there'
        if (len_trim(restart_write) > 0) call write_restart(trim(restart_write))
    end subroutine run_corrected

    ! =============================== faithful run ===============================
    subroutine run_faithful()
        !! The original program's constant-current discharge, step for step.
        integer :: it, status
        integer :: last_write                 ! an integer in the original (D-4)
        real(dp) :: write_every
        last_write = 0
        write_every = t_max/n_steps/200
        state = 'D'
        if (C_rate < 0) state = 'C'
        do it = 1, n_steps
            if (it == 1) then
                call write_row(.true.)
            else if ((time - last_write)/3600 >= write_every) then
                call write_row(.false.)
                last_write = int(time - dt)
            else if (it >= n_steps) then
                call write_row(.false.)
            else if (c(IP1,nj) >= 99.0_dp .and. state == 'C') then
                call write_row(.false.)
                exit_reason = 'end_of_charge'
                exit
            else if (ieee_is_nan(dc(IC,1))) then
                call write_row(.false.)
                exit_reason = 'nan'
                exit
            else if (time >= 99.0_dp*3600.0_dp) then
                call write_row(.false.)
                exit_reason = 'max_time'
                exit
            end if
            if (state == 'D') then
                mAhg = mAhg + 1000.0_dp*i_spec*dt/3600.0_dp
            else if (state == 'C') then
                mAhg = mAhg - 1000.0_dp*i_spec*dt/3600.0_dp
            end if
            call assemble(dt)
            call band_solve(NV, nj, A, B, Dm, G, dc, status, pivot=PIVOT_LEGACY)
            if (status /= BAND_OK) dc = ieee_value(1.0_dp, ieee_quiet_nan)
            c = c + dc
            nsolve = it
            if (state == 'R') then
                dt = dt*1.0001_dp
            else
                dt = t_max/real(n_steps, dp)
            end if
            time = time + dt
        end do
    end subroutine run_faithful

    ! =============================== protocol (corrected mode) ===============================
    subroutine parse_protocol()
        !! Parse `steps` (docs/protocol.md) and expand it `cycles` times.
        character(len=len(steps)) :: txt, part
        character(len=64) :: word, key, given     ! given: the step's keys so far, between blanks
        integer :: n1, k, pos, semi, cyc, w0, w1, eqp, ios
        real(dp) :: val
        real(dp), allocatable :: tC(:), tV(:), tT(:), tVmin(:), tVmax(:), tImin(:)
        integer, allocatable :: tk(:)
        logical :: hasC, hasV

        txt = adjustl(steps)
        if (len_trim(txt) == 0) then
            allocate(skind(1), sC(1), sV(1), sT(1), sVmin(1), sVmax(1), sImin(1))
            nstep = 1
            skind = K_CC; sC = C_rate; sV = 0.0_dp; sT = -1.0_dp; sVmin = V_min; sVmax = V_max; sImin = -1.0_dp
            return
        end if
        n1 = count_steps(txt)
        allocate(tk(n1), tC(n1), tV(n1), tT(n1), tVmin(n1), tVmax(n1), tImin(n1))
        pos = 1
        k = 0
        do while (pos <= len_trim(txt))
            semi = index(txt(pos:), ';')
            if (semi == 0) then
                part = txt(pos:)
                pos = len_trim(txt) + 1
            else
                part = txt(pos:pos+semi-2)
                pos = pos + semi
            end if
            part = adjustl(part)
            if (len_trim(part) == 0) cycle
            k = k + 1
            tC(k) = 0.0_dp; tV(k) = 0.0_dp; tT(k) = -1.0_dp; tVmin(k) = V_min; tVmax(k) = V_max; tImin(k) = -1.0_dp
            hasC = .false.; hasV = .false.; given = ' '
            w0 = 1
            call next_word(part, w0, w1, word)
            select case (lower(word))
            case ('cc');   tk(k) = K_CC
            case ('cv');   tk(k) = K_CV
            case ('rest'); tk(k) = K_REST
            case default;  call proto_error(k, 'unknown step type '//trim(word))
            end select
            w0 = w1
            do
                call next_word(part, w0, w1, word)
                if (len_trim(word) == 0) exit
                w0 = w1
                eqp = index(word, '=')
                if (eqp == 0) call proto_error(k, 'expected key=value, got '//trim(word))
                key = lower(word(:eqp-1))
                word = word(eqp+1:)
                call fix_exponent(word)
                val = 0.0_dp
                read(word, *, iostat=ios) val
                if (ios /= 0 .or. verify(trim(word), '+-.0123456789eE') /= 0 .or. .not. ieee_is_finite(val)) &
                    call proto_error(k, 'bad number '//trim(word))
                if (index(given, ' '//trim(key)//' ') > 0) call proto_error(k, trim(key)//' appears twice')
                given = trim(given)//' '//key
                select case (tk(k))
                case (K_CC)
                    select case (key)
                    case ('c');    tC(k) = val; hasC = .true.
                    case ('t');    tT(k) = val
                    case ('vmin'); tVmin(k) = val
                    case ('vmax'); tVmax(k) = val
                    case default;  call proto_error(k, 'cc does not take '//trim(key))
                    end select
                case (K_CV)
                    select case (key)
                    case ('v');    tV(k) = val; hasV = .true.
                    case ('t');    tT(k) = val
                    case ('imin'); tImin(k) = val
                    case default;  call proto_error(k, 'cv does not take '//trim(key))
                    end select
                case (K_REST)
                    if (key /= 't') call proto_error(k, 'rest does not take '//trim(key))
                    tT(k) = val
                end select
                if (key == 't' .and. val <= 0) call proto_error(k, 't must be positive')
            end do
            if (tk(k) == K_CC .and. .not. hasC) call proto_error(k, 'cc needs C=')
            if (tk(k) == K_CV .and. .not. hasV) call proto_error(k, 'cv needs V=')
            if (tk(k) == K_CV .and. tT(k) < 0 .and. tImin(k) < 0) call proto_error(k, 'cv needs t= or Imin= to end')
            if (tk(k) == K_REST .and. tT(k) < 0) call proto_error(k, 'rest needs t=')
        end do
        cyc = cycles
        nstep = k*cyc
        allocate(skind(nstep), sC(nstep), sV(nstep), sT(nstep), sVmin(nstep), sVmax(nstep), sImin(nstep))
        skind = [(tk(1:k), n1 = 1, cyc)]
        sC = [(tC(1:k), n1 = 1, cyc)]
        sV = [(tV(1:k), n1 = 1, cyc)]
        sT = [(tT(1:k), n1 = 1, cyc)]
        sVmin = [(tVmin(1:k), n1 = 1, cyc)]
        sVmax = [(tVmax(1:k), n1 = 1, cyc)]
        sImin = [(tImin(1:k), n1 = 1, cyc)]
    end subroutine parse_protocol

    integer function count_steps(txt)
        character(len=*), intent(in) :: txt
        integer :: i
        count_steps = 1
        do i = 1, len_trim(txt)
            if (txt(i:i) == ';') count_steps = count_steps + 1
        end do
    end function count_steps

    subroutine next_word(str, i0, i1, word)
        !! The next blank-separated word of str at or after position i0; i1 is the position after it.
        character(len=*), intent(in) :: str
        integer, intent(in) :: i0
        integer, intent(out) :: i1
        character(len=*), intent(out) :: word
        integer :: i, j
        word = ''
        i = i0
        do while (i <= len_trim(str))
            if (str(i:i) /= ' ') exit
            i = i + 1
        end do
        j = i
        do while (j <= len_trim(str))
            if (str(j:j) == ' ') exit
            j = j + 1
        end do
        if (j > i) word = str(i:j-1)
        i1 = j
    end subroutine next_word

    function lower(str) result(out)
        character(len=*), intent(in) :: str
        character(len=len(str)) :: out
        integer :: i
        out = str
        do i = 1, len(str)
            if (str(i:i) >= 'A' .and. str(i:i) <= 'Z') out(i:i) = achar(iachar(str(i:i)) + 32)
        end do
    end function lower

    subroutine fix_exponent(word)
        !! Accept Fortran d exponents written in lower case as well.
        character(len=*), intent(inout) :: word
        integer :: i
        do i = 1, len_trim(word)
            if (word(i:i) == 'd' .or. word(i:i) == 'D') word(i:i) = 'e'
        end do
    end subroutine fix_exponent

    subroutine proto_error(k, msg)
        integer, intent(in) :: k
        character(len=*), intent(in) :: msg
        write(error_unit,'(A,I0,A)') 'protocol step ', k, ': '//msg
        error stop 2
    end subroutine proto_error

    subroutine run_protocol()
        !! Run the protocol steps in order (docs/protocol.md).
        integer :: k
        real(dp) :: I, last_write
        logical :: finished

        I = 0.0_dp
        if (skind(1) == K_CC) I = sC(1)*i_1C
        i_app = I
        call write_row_c(.true., 1)
        if (restarted .and. skind(1) == K_CV) I = I_restart   ! as after the run the restart came from
        last_write = time
        do k = 1, nstep
            call run_step(k, I, last_write, finished)
            if (.not. finished) return
        end do
        if (nstep > 1) exit_reason = 'end_of_protocol'
    end subroutine run_protocol

    subroutine run_step(k, I, last_write, finished)
        !! Protocol step k. exit_reason is why it ended; finished = .false. if the run ends with it.
        integer, intent(in) :: k
        real(dp), intent(inout) :: I, last_write     ! current [A/cm2]; time of the last output row [s]
        logical, intent(out) :: finished
        logical :: adaptive, stopped, ok, have_prev, clipped, redo
        character(len=16) :: why
        ! adaptive steps (see driver.py): the next step, the step before this one and its start state
        real(dp) :: h, h_done, t_step, h_next, h_max, hp, I_start, write_after
        real(dp), allocatable :: c0(:,:), xc0(:,:), cp(:,:), xcp(:,:)

        allocate(c0(NV,nj), xc0(nxc,nl), cp(NV,nj), xcp(nxc,nl))
        adaptive = trim(dt_mode) == 'adaptive'
        h_max = write_interval
        if (dt_max > 0.0_dp) h_max = dt_max
        write_after = write_interval
        if (adaptive) write_after = write_interval*(1.0_dp - 1.0e-12_dp)
        finished = .false.
        t_step = 0.0_dp
        if (skind(k) == K_CC) then
            I = sC(k)*i_1C
        else if (skind(k) == K_REST) then
            I = 0.0_dp
        end if
        h_next = dt
        have_prev = .false.
        hp = 0.0_dp
        do
            if (adaptive) then
                h = min(h_next, h_max, last_write + write_interval - time)
                if (sT(k) >= 0) h = min(h, sT(k) - t_step)
                clipped = h < h_next
                I_start = I
                c0 = c
                xc0 = xc
            else
                h = dt
                if (sT(k) >= 0) h = min(dt, sT(k) - t_step)
            end if
            if (skind(k) == K_CV) then
                call cv_advance(h, sV(k), I, ok, h_done)
                stopped = sImin(k) >= 0 .and. abs(I) <= sImin(k)*i_1C
                why = 'current_limit'
            else
                i_app = I
                call advance(h, h_done, stopped, ok, skind(k) == K_CC, sVmin(k), sVmax(k))
                why = 'cutoff_high'
                if (stopped) then
                    if (cell_voltage() <= sVmin(k)) why = 'cutoff_low'
                end if
            end if
            i_app = I
            if (.not. ok) then
                ! keep the sub-steps completed before the failure: the limit is judged where it was reached
                if (skind(k) /= K_CV .and. h_done > 0.0_dp) call count_step(I, h_done)
                call write_row_c(.false., k)
                exit_reason = limit_reason()
                return
            end if
            if (adaptive .and. .not. stopped) then
                call adapt_step(h_done, clipped, c0, xc0, cp, xcp, hp, have_prev, h_next, redo)
                if (redo) then
                    c = c0
                    xc = xc0
                    I = I_start
                    i_app = I
                    cycle
                end if
            end if
            call count_step(I, h_done)
            t_step = t_step + h_done
            if (any(ieee_is_nan(c)) .or. any(ieee_is_nan(xc))) then
                call write_row_c(.false., k)
                exit_reason = 'nan'
                return
            end if
            if (stopped .or. (sT(k) >= 0 .and. t_step >= sT(k)*(1.0_dp - 1.0e-12_dp))) then
                call write_row_c(.false., k)
                last_write = time
                exit_reason = 'duration'
                if (stopped) exit_reason = why
                finished = .true.
                return
            end if
            if (time - last_write >= write_after) then
                call write_row_c(.false., k)
                last_write = time
            end if
            if (time >= 99.0_dp*3600.0_dp) then
                call write_row_c(.false., k)
                exit_reason = 'max_time'
                return
            end if
        end do
    end subroutine run_step

    subroutine count_step(I, h)
        !! The capacity, the time and the number of steps after a step of length h at current I.
        real(dp), intent(in) :: I, h
        mAhg = mAhg + 1000.0_dp*(I/mass_area)*h/3600.0_dp
        time = time + h
        nsolve = nsolve + 1
    end subroutine count_step

    subroutine adapt_step(h_done, clipped, c0, xc0, cp, xcp, hp, have_prev, h_next, redo)
        !! The next adaptive step h_next from the local error of the step just made; redo: that error is too large.
        !! The step becomes the one before the next: its start state goes to cp and xcp, its length to hp.
        real(dp), intent(in) :: h_done
        logical, intent(in) :: clipped
        real(dp), intent(in) :: c0(:,:), xc0(:,:)
        real(dp), intent(inout) :: cp(:,:), xcp(:,:)
        real(dp), intent(inout) :: hp, h_next
        logical, intent(inout) :: have_prev
        logical, intent(out) :: redo
        real(dp) :: err, fac
        redo = .false.
        fac = 2.0_dp
        if (have_prev) then
            err = local_error(c0, xc0, cp, xcp, h_done, hp)
            if (err /= 0.0_dp) fac = min(2.0_dp, max(0.2_dp, 0.9_dp/sqrt(err)))
            if (err > 1.0_dp .and. h_done > dt_min) then
                h_next = max(dt_min, h_done*fac)      ! redo the step, shorter
                redo = .true.
                return
            end if
        end if
        cp = c0
        xcp = xc0
        hp = h_done
        have_prev = .true.
        if (.not. (clipped .and. fac >= 1.0_dp)) h_next = max(dt_min, h_done*fac)
    end subroutine adapt_step

    real(dp) function local_error(c0, xc0, cp, xcp, h, hp)
        !! Backward Euler's local error estimate (driver.py): h/(h + hp) times the weighted RMS of the new state
        !! (c, xc) less the linear predictor through cp, xcp (hp before c0, xc0) and c0, xc0; weights atol + rtol*|x|.
        real(dp), intent(in) :: c0(:,:), xc0(:,:), cp(:,:), xcp(:,:), h, hp
        real(dp) :: s, pred
        integer :: j, v, l, q, n
        s = 0.0_dp
        n = 0
        do j = 1, nj
            do v = 1, NV
                pred = c0(v,j) + (h/hp)*(c0(v,j) - cp(v,j))
                s = s + ((c(v,j) - pred)/(atol + rtol*abs(c(v,j))))**2
                n = n + 1
            end do
        end do
        do l = 1, nl
            do q = 1, nxc
                pred = xc0(q,l) + (h/hp)*(xc0(q,l) - xcp(q,l))
                s = s + ((xc(q,l) - pred)/(atol + rtol*abs(xc(q,l))))**2
                n = n + 1
            end do
        end do
        local_error = h/(h + hp)*sqrt(s/real(n, dp))
    end function local_error

    subroutine cv_advance(h, V_set, I, ok, h_done)
        !! A constant-voltage sub-step: cv_step over h, halved (down to 1e-10 s) while no current holds V_set
        !! for that long (see driver.cv_advance in Python). On failure, c, xc and I are as on entry and h_done = 0.
        real(dp), intent(in) :: h, V_set
        real(dp), intent(inout) :: I
        logical, intent(out) :: ok
        real(dp), intent(out) :: h_done
        real(dp) :: I_guess, c_begin(NV,nj), xc_begin(nxc,nl)
        I_guess = I
        c_begin = c
        xc_begin = xc
        h_done = h
        do
            c = c_begin
            xc = xc_begin
            I = I_guess
            call cv_step(h_done, V_set, I, ok)
            if (ok) return
            if (h_done/2 < 1.0e-10_dp) exit
            h_done = h_done/2
        end do
        c = c_begin
        xc = xc_begin
        I = I_guess
        h_done = 0.0_dp
    end subroutine cv_advance

    subroutine cv_step(h, V_set, I, ok)
        !! One constant-voltage time step: find I with V(I) = V_set (see simulate.cv_step in Python).
        real(dp), intent(in) :: h, V_set
        real(dp), intent(inout) :: I
        logical, intent(out) :: ok
        real(dp), parameter :: tol = 1.0e-9_dp
        real(dp) :: c_start(NV,nj), xc_start(nxc,nl), fI, grow, a, b, fa, fb
        logical :: have_a, have_b, good
        integer :: it, side
        c_start = c
        xc_start = xc
        ok = .false.
        call cv_feval(h, V_set, c_start, xc_start, I, fI, good)
        if (good .and. abs(fI) <= tol) then
            ok = .true.
            return
        end if
        grow = max(abs(I), 1.0e-2_dp*i_1C)
        have_a = .false.; have_b = .false.
        a = 0; b = 0; fa = 0; fb = 0
        do it = 1, 60
            if (fI > 0) then
                a = I; fa = fI; have_a = .true.
                if (have_b) exit
                if (I < 0) then
                    I = 0.0_dp
                else
                    I = I + grow
                end if
            else
                b = I; fb = fI; have_b = .true.
                if (have_a) exit
                if (I > 0) then
                    I = 0.0_dp
                else
                    I = I - grow
                end if
            end if
            grow = grow*2.0_dp
            call cv_feval(h, V_set, c_start, xc_start, I, fI, good)
            if (good .and. abs(fI) <= tol) then
                ok = .true.
                return
            end if
        end do
        if (.not. (have_a .and. have_b)) then
            c = c_start
            xc = xc_start
            return
        end if
        side = 0
        do it = 1, 200
            if (ieee_is_finite(fa) .and. ieee_is_finite(fb)) then
                I = (a*fb - b*fa)/(fb - fa)
                if (.not. (a < I .and. I < b)) I = 0.5_dp*(a + b)
            else
                I = 0.5_dp*(a + b)
            end if
            call cv_feval(h, V_set, c_start, xc_start, I, fI, good)
            if (abs(fI) <= tol .or. (b - a) <= 1.0e-14_dp*i_1C) then
                ! a collapsed bracket can sit on the edge of the currents for which a step converges, next
                ! to a state far from V_set: accept only a state on the set voltage
                ok = good .and. abs(fI) <= 1.0e-6_dp
                if (.not. ok) then
                    c = c_start
                    xc = xc_start
                end if
                return
            end if
            if (fI > 0) then
                a = I; fa = fI
                if (side == 1 .and. ieee_is_finite(fb)) fb = fb*0.5_dp
                side = 1
            else
                b = I; fb = fI
                if (side == -1 .and. ieee_is_finite(fa)) fa = fa*0.5_dp
                side = -1
            end if
        end do
        c = c_start
        xc = xc_start
    end subroutine cv_step

    subroutine cv_feval(h, V_set, c_start, xc_start, Itry, fval, success)
        !! f(I) = V - V_set after one Newton step from c_start; +/-inf if the step fails.
        real(dp), intent(in) :: h, V_set, c_start(NV,nj), xc_start(nxc,nl), Itry
        real(dp), intent(out) :: fval
        logical, intent(out) :: success
        c = c_start
        xc = xc_start
        i_app = Itry
        call newton_step(h, success)
        if (success) then
            fval = cell_voltage() - V_set
        else
            fval = ieee_value(1.0_dp, ieee_positive_inf)
            if (Itry >= 0) fval = -fval
        end if
    end subroutine cv_feval

    ! =============================== input ===============================
    subroutine read_input(path)
        character(len=*), intent(in) :: path
        character(len=256) :: msg
        integer :: u, ios
        logical :: exists
        inquire(file=path, exist=exists)
        if (.not. exists) then
            write(error_unit,'(A)') 'input file not found: '//path
            error stop 2
        end if
        open(newunit=u, file=path, status='old', action='read')
        call check_syntax(u)
        rewind(u); read(u, nml=cell, iostat=ios, iomsg=msg);        call check(ios, 'cell', msg)
        rewind(u); read(u, nml=electrolyte, iostat=ios, iomsg=msg); call check(ios, 'electrolyte', msg)
        rewind(u); read(u, nml=active, iostat=ios, iomsg=msg);      call check(ios, 'active', msg)
        rewind(u); read(u, nml=constants, iostat=ios, iomsg=msg);   call check(ios, 'constants', msg)
        rewind(u); read(u, nml=operation, iostat=ios, iomsg=msg);   call check(ios, 'operation', msg)
        rewind(u); read(u, nml=numerics, iostat=ios, iomsg=msg);    call check(ios, 'numerics', msg)
        rewind(u); read(u, nml=protocol, iostat=ios, iomsg=msg);    call check(ios, 'protocol', msg)
        rewind(u); read(u, nml=output, iostat=ios, iomsg=msg);      call check(ios, 'output', msg)
        rewind(u); read(u, nml=agglomerate, iostat=ios, iomsg=msg); call check(ios, 'agglomerate', msg)
        close(u)
    end subroutine read_input

    subroutine check_syntax(u)
        !! The file must hold only closed groups of `name = value` entries: known groups, each once; in a group,
        !! each name once, with one finite value. NAMELIST input accepts or silently skips most other text.
        integer, intent(in) :: u
        character(len=12), parameter :: known(9) = [character(len=12) :: 'cell', 'electrolyte', 'active', &
            'constants', 'operation', 'numerics', 'protocol', 'output', 'agglomerate']
        logical :: seen(size(known)), comment
        character(len=1) :: ch, quote
        character(len=64) :: group, name                ! the open group; the last name in it
        character(len=:), allocatable :: word, last     ! the word being read; the word before it
        character(len=:), allocatable :: names          ! the group's names so far, between blanks
        integer :: ios, g, nwords                       ! nwords: since the group's start or the last '='
        real(dp) :: x
        seen = .false.; comment = .false.; quote = ' '
        group = ' '; name = ' '; names = ' '; word = ''; last = ''; nwords = 0
        rewind(u)
        do
            read(u, '(A)', advance='no', iostat=ios) ch
            if (is_iostat_end(ios)) exit
            if (is_iostat_eor(ios)) then
                ch = ' '
                comment = .false.
            end if
            if (comment) cycle
            if (quote /= ' ') then                      ! quoted text is one word
                if (ch == quote) quote = ' '
                cycle
            end if
            if (index(' ,=/&!''"'//achar(9)//achar(13), ch) == 0) then
                word = word//ch
                cycle
            end if
            if (len(word) > 0) then                     ! ch ends a word
                if (word(1:1) == '&') then
                    group = lower(word(2:))
                    g = findloc(known, group, 1)
                    if (g == 0) call bad_input('unknown namelist group &'//trim(group))
                    if (seen(g)) call bad_input('namelist group &'//trim(group)//' appears twice')
                    seen(g) = .true.
                    name = '&'//group; names = ' '; nwords = 0
                else
                    if (group == ' ') call bad_input('text outside a namelist group: '//word)
                    nwords = nwords + 1
                    last = word
                    x = 0
                    read(word, *, iostat=ios) x
                    if (ios == 0 .and. .not. ieee_is_finite(x)) &
                        call bad_input(''''//trim(name)//''' must be a finite number, got '//word)
                end if
                word = ''
            end if
            select case (ch)
            case ('!')
                comment = .true.
            case ('&')
                if (group /= ' ') call bad_input('namelist group &'//trim(group)//' has no closing /')
                word = '&'
            case ('''', '"')
                if (group == ' ') call bad_input('text outside a namelist group: '//ch)
                quote = ch
                nwords = nwords + 1
            case ('=', '/')
                if (group == ' ') call bad_input('text outside a namelist group: '//ch)
                ! since the last '=': its value, and before the next '=' that one's name
                if (nwords /= merge(0, 1, names == ' ') + merge(1, 0, ch == '=')) &
                    call bad_input('&'//trim(group)//': expected name = value after '//trim(name))
                nwords = 0
                if (ch == '/') then
                    group = ' '
                    cycle
                end if
                name = lower(last)
                if (index(names, ' '//trim(name)//' ') > 0) &
                    call bad_input(''''//trim(name)//''' appears twice in &'//trim(group))
                names = names//trim(name)//' '
            end select
        end do
        if (group /= ' ' .or. len(word) > 0) call bad_input('namelist group &'//trim(group)//' has no closing /')
        rewind(u)
    end subroutine check_syntax

    subroutine validate()
        !! Values no run can use are an error, as in the Python package (Params.validate).
        call need_all([character(len=16) :: &
                'L_cath_um', 'L_sep', 'tau_sep', 'D', 'c_bulk', 'z_plus', 'sigma', 'M', 'rho', 'Q_th', 'R_p', &
                'alpha_a', 'alpha_c', 'D_c', 'R_agg', 'k_Li', 'c_Li_ref', 'R', 'T', 'F', 'cs_init', 't_max', &
                'fd_step', 'newton_tol', 'dt_min', 'write_interval'], &
            [L_cath_um, L_sep, tau_sep, D, c_bulk, z_plus, sigma, M, rho, Q_th, R_p, alpha_a, alpha_c, D_c, &
                R_agg, k_Li, c_Li_ref, R, T, F, cs_init, t_max, fd_step, newton_tol, dt_min, write_interval] > 0, 'positive')
        call need_all([character(len=16) :: 'rtol', 'atol', 'dt_max', 'kappa_bg'], &
            [rtol, atol, dt_max, kappa_bg] >= 0, '0 or more')
        call need_all([character(len=16) :: 'eps', 't_plus', 'eps_agg'], &
            [eps, t_plus, eps_agg] > 0 .and. [eps, t_plus, eps_agg] < 1, 'between 0 and 1')
        call need_all([character(len=16) :: 'eps_sep', 'eps_AM', 'f_AM'], &
            [eps_sep, eps_AM, f_AM] > 0 .and. [eps_sep, eps_AM, f_AM] <= 1, 'above 0 and at most 1')
        call need_all([character(len=16) :: 'sep_node'], [sep_node] >= 3, 'at least 3')
        call need_all([character(len=16) :: 'n_steps', 'newton_max_iter', 'cycles'], &
            [n_steps, newton_max_iter, cycles] >= 1, 'at least 1')
        call need_all([character(len=16) :: 'profile_every'], [profile_every] >= 0, 'at least 0')
        call need(k_rxn > 0 .or. k_rxn == -1.0_dp, 'k_rxn must be positive')      ! -1: not given
        call need(z_minus < 0, 'z_minus must be negative')
        call need(nj - sep_node >= 3, 'nj - sep_node must be at least 3')
        call need(V_min < V_max, 'V_min must be below V_max')
        call need(rtol > 0 .or. atol > 0, 'rtol and atol must not both be 0')
        call need(dt_min <= merge(dt_max, write_interval, dt_max > 0), &
            'dt_min must be at most dt_max (write_interval if that is 0)')
    end subroutine validate

    subroutine need_all(names, ok, rule)
        character(len=*), intent(in) :: names(:), rule
        logical, intent(in) :: ok(:)
        integer :: i
        do i = 1, size(ok)
            call need(ok(i), trim(names(i))//' must be '//rule)
        end do
    end subroutine need_all

    subroutine need(ok, msg)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: msg
        if (.not. ok) call bad_input(msg)
    end subroutine need

    subroutine bad_input(msg)
        character(len=*), intent(in) :: msg
        write(error_unit,'(A)') msg
        error stop 2
    end subroutine bad_input

    subroutine check(ios, group, msg)
        integer, intent(in) :: ios
        character(len=*), intent(in) :: group, msg
        if (ios > 0) then
            write(error_unit,'(A)') 'error reading namelist group &'//group//': '//trim(msg)
            error stop 2
        end if
        ! ios < 0: group absent, keep defaults
    end subroutine check

    pure real(dp) function r32(x)
        !! Round to single precision (reproduces the original's single-precision literals).
        real(dp), intent(in) :: x
        r32 = real(real(x, sp), dp)
    end function r32

    ! =============================== setup ===============================
    subroutine setup()
        real(dp), parameter :: OCP_FIT(7) = [3.114559_dp, 4.438792_dp, 71.7352_dp, 70.85337_dp, &
                                             4.240252_dp, 68.5605_dp, 67.730082_dp]
        ! 10**0.966 as the original evaluated it: single precision, constant-folded
        real(dp), parameter :: K_FAITHFUL = 1.0e-8_dp*real(10.0_sp**0.966_sp, dp)
        real(dp) :: h_sep, h_cat, t_an, d_cat, d_an, u_cat, u_an
        integer :: j

        select case (trim(mode))
        case ('faithful')
            faithful = .true.
        case ('corrected')
            faithful = .false.
        case default
            write(error_unit,'(A)') 'mode must be ''faithful'' or ''corrected'''
            error stop 2
        end select
        if (trim(dt_mode) /= 'fixed' .and. trim(dt_mode) /= 'adaptive') then
            write(error_unit,'(A)') 'dt_mode must be one of (''fixed'', ''adaptive''), got '''//trim(dt_mode)//''''
            error stop 2
        end if
        if (trim(dt_mode) == 'adaptive' .and. faithful) then
            write(error_unit,'(A)') 'dt_mode=''adaptive'' needs mode=''corrected'''
            error stop 2
        end if

        if (faithful) then
            R = r32(R); c_bulk = r32(c_bulk); Q_th = r32(Q_th); M = r32(M); rho = r32(rho)
            phi1_init = r32(phi1_init); eps_sep = r32(eps_sep); eps_AM = r32(eps_AM); C_rate = r32(C_rate)
            if (k_rxn < 0) k_rxn = K_FAITHFUL
            lit36 = r32(3.6_dp)
            ocp_c = [(r32(OCP_FIT(j)), j = 1, 7)]
            eps_sep_face = eps          ! D-2
            phi1_sign = -1.0_dp         ! D-1
            full_current = .false.      ! D-11
        else
            if (k_rxn < 0) k_rxn = 1.0e-8_dp*10.0_dp**0.966_dp
            lit36 = 3.6_dp
            ocp_c = OCP_FIT
            eps_sep_face = eps_sep
            phi1_sign = 1.0_dp
            full_current = .true.
        end if

        if (faithful) then
            vf_AM = eps_AM
        else
            vf_AM = f_AM*(1.0_dp - eps)
        end if
        L_cath = L_cath_um*1.0e-4_dp
        spec_a = 3*vf_AM/R_p
        tortuosity = eps**bruggeman
        i_spec = Q_th*C_rate
        i_app = i_spec*L_cath*vf_AM*rho
        mass_area = L_cath*vf_AM*rho
        i_1C = Q_th*mass_area

        ! ion diffusivities and mobilities, then effective values per region
        t_an = 1.0_dp - t_plus
        d_cat = D*(1.0_dp + (t_an/t_plus))/(2.0_dp*t_an/t_plus)
        d_an = d_cat*t_an/t_plus
        u_cat = d_cat/(R*T)
        u_an = d_an/(R*T)
        dplus = d_cat; dminus = d_an
        if (len_trim(electrolyte_file) > 0 .and. .not. faithful) call read_electrolyte(trim(electrolyte_file))
        dcat_s = d_cat/tau_sep;    dan_s = d_an/tau_sep;    ucat_s = u_cat/tau_sep;    uan_s = u_an/tau_sep
        dcat_c = d_cat/tortuosity; dan_c = d_an/tortuosity; ucat_c = u_cat/tortuosity; uan_c = u_an/tortuosity

        s = sep_node
        allocate(dx(nj), aW(nj), aE(nj), bW(nj), bE(nj))
        h_sep = L_sep/real(sep_node - 2, dp)
        h_cat = L_cath/real(nj - sep_node - 1, dp)
        allocate(xpos(nj))                             ! node positions [cm] (make_mesh in Python)
        xpos = 0.0_dp
        do j = 2, sep_node - 1
            xpos(j) = h_sep*real(j - 1, dp) - h_sep/2.0_dp
        end do
        xpos(sep_node) = L_sep
        do j = sep_node + 1, nj - 1
            xpos(j) = L_sep + h_cat*real(j - sep_node, dp) - h_cat/2.0_dp
        end do
        xpos(nj) = L_cath + L_sep
        dx = 0.0_dp
        dx(2:s-1) = h_sep
        dx(s+1:nj-1) = h_cat
        aW = 0.0_dp; bW = 0.0_dp; aE = 0.0_dp; bE = 0.0_dp
        do j = 2, nj
            aW(j) = dx(j-1)/(dx(j-1) + dx(j))
            bW(j) = 2.0_dp/(dx(j-1) + dx(j))
        end do
        do j = 1, nj - 1
            aE(j) = dx(j)/(dx(j+1) + dx(j))
            bE(j) = 2.0_dp/(dx(j) + dx(j+1))
        end do
        call crystal_setup()
    end subroutine setup

    subroutine crystal_setup()
        !! Validate the particle-model inputs and build the crystal mesh (see crystal.py in Python):
        !! vertex-centred finite volumes, nodes at r_j = j h, volumes over [r_j - h/2, r_j + h/2] in [0, R].
        integer :: k, j
        real(dp) :: rr, rW, rE
        character(len=16) :: buf
        if (trim(particle_model) /= 'uniform' .and. trim(particle_model) /= 'crystal' .and. &
            trim(particle_model) /= 'agglomerate') then
            write(error_unit,'(A)') 'particle_model must be one of (''uniform'', ''crystal'', ''agglomerate''), got '''// &
                trim(particle_model)//''''
            error stop 2
        end if
        select case (trim(crystal_shape))
        case ('slab');     k = 0
        case ('cylinder'); k = 1
        case ('sphere');   k = 2
        case default
            write(error_unit,'(A)') 'crystal_shape must be one of (''slab'', ''cylinder'', ''sphere''), got '''// &
                trim(crystal_shape)//''''
            error stop 2
        end select
        crystal = trim(particle_model) == 'crystal'
        agglom = trim(particle_model) == 'agglomerate'
        nl = 0
        nxc = nj_crystal
        if (agglom) call agg_setup()
        if (.not. crystal) return
        if (faithful) then
            write(error_unit,'(A)') 'particle_model=''crystal'' needs mode=''corrected'''
            error stop 2
        end if
        if (nj_crystal < 4) then
            write(buf,'(I0)') nj_crystal
            write(error_unit,'(A)') 'nj_crystal must be at least 4, got '//trim(buf)
            error stop 2
        end if
        nl = nj - 1 - s
        xtal_h = R_p/real(nj_crystal - 1, dp)
        allocate(xtal_V(nj_crystal), xtal_A(nj_crystal - 1))
        do j = 1, nj_crystal
            rr = xtal_h*real(j - 1, dp)
            if (j == nj_crystal) rr = R_p
            rW = max(rr - xtal_h/2.0_dp, 0.0_dp)
            rE = min(rr + xtal_h/2.0_dp, R_p)
            xtal_V(j) = (ipow(rE, k + 1) - ipow(rW, k + 1))/real(k + 1, dp)
        end do
        do j = 1, nj_crystal - 1
            xtal_A(j) = ipow(xtal_h*(real(j - 1, dp) + 0.5_dp), k)
        end do
        xtal_AR = ipow(R_p, k)
        a_x = real(k + 1, dp)*vf_AM/R_p
    end subroutine crystal_setup

    pure real(dp) function ipow(x, n)
        !! x**n by repeated multiplication (the same rounding as the C++ program)
        real(dp), intent(in) :: x
        integer, intent(in) :: n
        integer :: q
        ipow = 1.0_dp
        do q = 1, n
            ipow = ipow*x
        end do
    end function ipow

    ! =============================== kinetics ===============================
    real(dp) function cs_max()
        cs_max = (rho/M)*M*Q_th*1000.0_dp*lit36/F
    end function cs_max

    real(dp) function ocp(cs, cc)
        !! Open-circuit potential [V]; corrected mode adds the Nernst term (RT/F) ln(c/c_bulk) (D-14).
        real(dp), intent(in) :: cs, cc
        real(dp) :: th
        th = (cs/(rho/M))/(M*Q_th*1000.0_dp*lit36/F)
        ocp = ocp_c(1) + ocp_c(2)*atan(-(ocp_c(3)*th) + ocp_c(4)) - ocp_c(5)*atan(-(ocp_c(6)*th) + ocp_c(7))
        if (.not. faithful) ocp = ocp + R*T/F*log(cc/c_bulk)
    end function ocp

    real(dp) function rate(cc, cs, p1, p2)
        !! Butler-Volmer current density per interfacial area [A/cm2], anodic positive.
        real(dp), intent(in) :: cc, cs, p1, p2
        real(dp) :: eta, i0
        eta = p1 - p2 - ocp(cs, cc)
        i0 = F*k_rxn*(cc**alpha_a)*((cs_max() - cs)**alpha_a)*(cs**alpha_c)
        if (faithful) i0 = r32(i0)     ! D-4: implicitly single precision in the original
        rate = i0*(exp(alpha_a*F*eta/(R*T)) - exp(-(alpha_c*F*eta/(R*T))))
    end function rate

    subroutine rate_derivs(cc, cs, p1, p2, i, di)
        !! Rate and finite-difference derivatives w.r.t. (c, phi1, phi2, cs) (D-6); faithful mode only.
        real(dp), intent(in) :: cc, cs, p1, p2
        real(dp), intent(out) :: i, di(NV)
        real(dp) :: h
        h = fd_step
        i = rate(cc, cs, p1, p2)
        if (cc <= h) then
            di(IC) = (rate(cc + h, cs, p1, p2) - i)/h
        else
            di(IC) = (rate(cc + h, cs, p1, p2) - rate(cc - h, cs, p1, p2))/(2.0_dp*h)
        end if
        if (cs <= h) then
            di(ICS) = (rate(cc, cs + h, p1, p2) - i)/h
        else
            di(ICS) = (rate(cc, cs + h, p1, p2) - rate(cc, cs - h, p1, p2))/(2.0_dp*h)
        end if
        di(IP1) = (rate(cc, cs, p1 + h, p2) - rate(cc, cs, p1 - h, p2))/(2.0_dp*h)
        di(IP2) = (rate(cc, cs, p1, p2 + h) - rate(cc, cs, p1, p2 - h))/(2.0_dp*h)
    end subroutine rate_derivs

    ! =============================== corrected-mode time step ===============================
    ! Corrected mode is solved in log variables (docs/model.md section 10): column IC holds
    ! u = ln(c/c_bulk) and column ICS the particles' log-odds s = ln(theta/(1-theta)), so c > 0 and
    ! 0 < theta < 1 by construction; ion fluxes use exponential fitting (Scharfetter-Gummel);
    ! kappa_bg keeps phi2 defined where the salt is exhausted. Residuals R(x) = 0, G = -R.

    pure real(dp) function bern(x)
        !! B(x) = x/(e^x - 1), with its series near 0.
        real(dp), intent(in) :: x
        if (abs(x) < 1.0e-3_dp) then
            bern = 1.0_dp - x/2.0_dp + x*x/12.0_dp
        else if (x > 700.0_dp) then
            bern = x*exp(-x)
        else
            bern = x/(exp(x) - 1.0_dp)
        end if
    end function bern

    pure real(dp) function bern_p(x)
        !! B'(x) = B(x) (1 - B(-x)) / x, with its series near 0.
        real(dp), intent(in) :: x
        if (abs(x) < 1.0e-3_dp) then
            bern_p = -0.5_dp + x/6.0_dp - x**3/180.0_dp
        else
            bern_p = bern(x)*(1.0_dp - bern(-x))/x
        end if
    end function bern_p

    pure real(dp) function softplus(x)
        real(dp), intent(in) :: x
        softplus = max(x, 0.0_dp) + log(1.0_dp + exp(-abs(x)))
    end function softplus

    pure real(dp) function sigm(x)
        !! 1/(1 + e^-x) without cancellation for either sign (use sigm(-x) for 1 - sigm(x)).
        real(dp), intent(in) :: x
        real(dp) :: e
        e = exp(-abs(x))
        if (x >= 0.0_dp) then
            sigm = 1.0_dp/(1.0_dp + e)
        else
            sigm = e/(1.0_dp + e)
        end if
    end function sigm

    subroutine lrate(x, i, di)
        !! Butler-Volmer in the log variables: i_n and d i_n / d(u, phi1, phi2, s). U is the arctangent
        !! fit, plus the thermodynamic tails (D-16) and the electrolyte Nernst term (D-14).
        real(dp), intent(in) :: x(NV)
        real(dp), intent(out) :: i, di(NV)
        real(dp), parameter :: theta_tail = 1.0e-4_dp
        real(dp) :: rtf, ff, th, om, z1, z2, fit, dfit, se, tail, dtail, dU_ds, ln_i0, eta, ea, ec, di_deta
        rtf = R*T/F
        ff = 1.0_dp/rtf
        th = sigm(x(ICS)); om = sigm(-x(ICS))     ! theta and 1 - theta
        z1 = -(ocp_c(3)*th) + ocp_c(4); z2 = -(ocp_c(6)*th) + ocp_c(7)
        fit = ocp_c(1) + ocp_c(2)*atan(z1) - ocp_c(5)*atan(z2)
        dfit = ocp_c(2)*(-ocp_c(3))/(1.0_dp + z1*z1) - ocp_c(5)*(-ocp_c(6))/(1.0_dp + z2*z2)
        se = log(theta_tail/(1.0_dp - theta_tail))
        tail = rtf*(softplus(se - x(ICS)) - softplus(x(ICS) + se))
        dtail = -rtf*(sigm(se - x(ICS)) + sigm(x(ICS) + se))
        dU_ds = dfit*th*om + dtail
        ln_i0 = log(F*k_rxn*c_bulk**alpha_a*cs_max()**(alpha_a + alpha_c)) + alpha_a*x(IC) &
                - alpha_a*softplus(x(ICS)) - alpha_c*softplus(-x(ICS))
        eta = x(IP1) - x(IP2) - (fit + tail + rtf*x(IC))
        ea = exp(ln_i0 + alpha_a*ff*eta)
        ec = exp(ln_i0 - alpha_c*ff*eta)
        i = ea - ec
        di_deta = alpha_a*ff*ea + alpha_c*ff*ec
        di(IC) = i*alpha_a - di_deta*rtf
        di(IP1) = di_deta
        di(IP2) = -di_deta
        di(ICS) = i*(-alpha_a*th + alpha_c*om) - di_deta*dU_ds
    end subroutine lrate

    subroutine sg_face(xa, xb, gf, gsf, Fv, dFa, dFb)
        !! Face fluxes (N+, i1, i2) from state xa to state xb and their derivatives (Scharfetter-Gummel).
        !! gf = eps/(tau h), gsf = (1-eps) sigma/h.
        real(dp), intent(in) :: xa(NV), xb(NV), gf, gsf
        real(dp), intent(out) :: Fv(3), dFa(3,NV), dFb(3,NV)
        real(dp) :: ff, ca, cb, d, Bp, Bm, dBp, dBm, Np, Nm, dNp_dd, dNm_dd, kb
        if (tabulated) then
            call table_face(xa, xb, gf, gsf, Fv, dFa, dFb)
            return
        end if
        ff = F/(R*T)
        ca = c_bulk*exp(xa(IC)); cb = c_bulk*exp(xb(IC))
        d = ff*(xb(IP2) - xa(IP2))
        Bp = bern(d); Bm = bern(-d); dBp = bern_p(d); dBm = bern_p(-d)
        Np = gf*dplus*(Bp*ca - Bm*cb)
        Nm = gf*dminus*(Bm*ca - Bp*cb)
        dNp_dd = gf*dplus*(dBp*ca + dBm*cb)
        dNm_dd = gf*dminus*(-dBm*ca - dBp*cb)
        kb = gf*kappa_bg
        Fv(1) = Np
        Fv(2) = -gsf*(xb(IP1) - xa(IP1))
        Fv(3) = F*(Np - Nm) - kb*(xb(IP2) - xa(IP2))
        dFa = 0.0_dp; dFb = 0.0_dp
        dFa(1,IC) = gf*dplus*Bp*ca
        dFb(1,IC) = -gf*dplus*Bm*cb
        dFa(1,IP2) = -ff*dNp_dd
        dFb(1,IP2) = ff*dNp_dd
        dFa(2,IP1) = gsf
        dFb(2,IP1) = -gsf
        dFa(3,IC) = F*(dFa(1,IC) - gf*dminus*Bm*ca)
        dFb(3,IC) = F*(dFb(1,IC) + gf*dminus*Bp*cb)
        dFa(3,IP2) = -F*ff*(dNp_dd - dNm_dd) + kb
        dFb(3,IP2) = F*ff*(dNp_dd - dNm_dd) - kb
    end subroutine sg_face

    ! =============================== electrolyte table (docs/model.md section 14) ===============================
    subroutine read_electrolyte(path)
        !! Read the table (c, D, kappa, t+, thermodynamic factor per row; '#' and '!' start comment lines) and
        !! compute the PCHIP slopes of D, kappa/c, t+ and the factor in ln c.
        character(len=*), intent(in) :: path
        character(len=1024) :: line
        real(dp) :: row(5), last
        real(dp), allocatable :: h(:), dl(:,:)
        integer :: u, ios, pass, n, i, v, k
        real(dp) :: w1, w2
        open(newunit=u, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call restart_error('cannot read electrolyte_file '//path)
        do pass = 1, 2                                  ! count and check the rows, then keep them
            n = 0; last = 0.0_dp
            do
                read(u,'(A)', iostat=ios) line
                if (ios /= 0) exit
                do i = 1, len_trim(line)
                    if (line(i:i) == achar(9) .or. line(i:i) == achar(13)) line(i:i) = ' '
                end do
                line = adjustl(line)
                if (len_trim(line) == 0 .or. line(1:1) == '#' .or. line(1:1) == '!') cycle
                n = n + 1
                if (.not. five_numbers(line, row)) &
                    call table_error(path, n, 'expected 5 numbers (c, D, kappa, t+, thermodynamic factor)')
                do i = 1, 5
                    if (i == 4) cycle
                    if (.not. (row(i) > 0.0_dp .and. row(i) <= huge(1.0_dp))) &
                        call table_error(path, n, 'c, D, kappa and the thermodynamic factor must be positive')
                end do
                if (.not. (row(4) > 0.0_dp .and. row(4) < 1.0_dp)) call table_error(path, n, 't+ must be between 0 and 1')
                if (row(1) <= last) call table_error(path, n, 'c must increase')
                last = row(1)
                if (pass == 2) then
                    tb_x(n) = log(row(1))
                    tb_y(:,n) = [row(2), row(3)/row(1), row(4), row(5)]
                end if
            end do
            if (n < 2) call restart_error(path//': a table needs at least 2 rows')
            if (pass == 1) then
                nt = n
                allocate(tb_x(nt), tb_y(4,nt), tb_m(4,nt))
                rewind(u)
            end if
        end do
        close(u)
        tb_top = last
        allocate(h(nt-1), dl(4,nt-1))
        do k = 1, nt - 1
            h(k) = tb_x(k+1) - tb_x(k)
            dl(:,k) = (tb_y(:,k+1) - tb_y(:,k))/h(k)
        end do
        tb_m = 0.0_dp
        do v = 1, 4
            if (nt == 2) then
                tb_m(v,:) = dl(v,1)
                cycle
            end if
            tb_m(v,1) = end_slope(h(1), h(2), dl(v,1), dl(v,2))
            tb_m(v,nt) = end_slope(h(nt-1), h(nt-2), dl(v,nt-1), dl(v,nt-2))
            do k = 2, nt - 1
                if (dl(v,k-1)*dl(v,k) > 0.0_dp) then
                    w1 = 2.0_dp*h(k) + h(k-1)
                    w2 = h(k) + 2.0_dp*h(k-1)
                    tb_m(v,k) = (w1 + w2)/(w1/dl(v,k-1) + w2/dl(v,k))
                end if
            end do
        end do
        tabulated = .true.
    end subroutine read_electrolyte

    logical function five_numbers(line, row)
        !! Read exactly five numbers separated by blanks, as the Python and C++ programs do. A list-directed read of
        !! the whole line would also take commas, empty cells, d exponents and trailing text.
        character(len=*), intent(in) :: line
        real(dp), intent(out) :: row(5)
        character(len=len(line)+1) :: rest
        integer :: v, i, k, ios
        five_numbers = .false.
        row = 0.0_dp
        rest = line
        do v = 1, 5
            rest = adjustl(rest)
            k = index(rest, ' ') - 1
            if (k < 1) return
            if (scan(rest(:k), ',;/*()''"dDqQ') > 0) return
            do i = 2, k                                 ! 1.0-6 is a number to Fortran only
                if (scan(rest(i:i), '+-') > 0 .and. scan(rest(i-1:i-1), 'eE') == 0) return
            end do
            read(rest(:k),*, iostat=ios) row(v)
            if (ios /= 0) return
            rest(:k) = ' '
        end do
        five_numbers = len_trim(rest) == 0
    end function five_numbers

    subroutine table_error(path, row, msg)
        character(len=*), intent(in) :: path, msg
        integer, intent(in) :: row
        character(len=16) :: buf
        write(buf,'(I0)') row
        call restart_error(path//', row '//trim(buf)//': '//msg)
    end subroutine table_error

    pure real(dp) function end_slope(h0, h1, d0, d1)
        !! PCHIP's one-sided slope at an end: h0, d0 of the end interval, h1, d1 of the next.
        real(dp), intent(in) :: h0, h1, d0, d1
        end_slope = ((2.0_dp*h0 + h1)*d0 - h0*d1)/(h0 + h1)
        if (end_slope*d0 <= 0.0_dp) then
            end_slope = 0.0_dp
        else if (d0*d1 <= 0.0_dp .and. abs(end_slope) > 3.0_dp*abs(d0)) then
            end_slope = 3.0_dp*d0
        end if
    end function end_slope

    subroutine table_values(lnc, y, dy)
        !! D, kappa/c, t+ and chi at ln c and their derivatives; the end values are held outside the rows.
        real(dp), intent(in) :: lnc
        real(dp), intent(out) :: y(4), dy(4)
        real(dp) :: h, q, y0, y1, m0, m1, a2, a3
        integer :: k, hi, mid, v
        if (lnc <= tb_x(1)) then
            y = tb_y(:,1); dy = 0.0_dp
            return
        else if (lnc >= tb_x(nt)) then
            y = tb_y(:,nt); dy = 0.0_dp
            return
        end if
        k = 1; hi = nt                                  ! tb_x(k) <= lnc < tb_x(hi)
        do while (hi - k > 1)
            mid = (k + hi)/2
            if (tb_x(mid) <= lnc) then
                k = mid
            else
                hi = mid
            end if
        end do
        h = tb_x(k+1) - tb_x(k)
        q = (lnc - tb_x(k))/h
        do v = 1, 4
            y0 = tb_y(v,k); y1 = tb_y(v,k+1)
            m0 = h*tb_m(v,k); m1 = h*tb_m(v,k+1)
            a2 = 3.0_dp*(y1 - y0) - 2.0_dp*m0 - m1
            a3 = m0 + m1 - 2.0_dp*(y1 - y0)
            y(v) = y0 + q*(m0 + q*(a2 + q*a3))
            dy(v) = (m0 + q*(2.0_dp*a2 + 3.0_dp*q*a3))/h
        end do
    end subroutine table_values

    subroutine table_face(xa, xb, gf, gsf, Fv, dFa, dFb)
        !! sg_face for a concentrated solution: each ion is an ideal ion (Scharfetter-Gummel, diffusivity
        !! Pp = t+ L or Pm = (1 - t+) L, L = kappa RT/(F^2 c)) plus the rest of its diffusion, -E grad(c), centred.
        !! The properties are taken at the mean ln c.
        real(dp), intent(in) :: xa(NV), xb(NV), gf, gsf
        real(dp), intent(out) :: Fv(3), dFa(3,NV), dFb(3,NV)
        real(dp) :: ff, ca, cb, dph, Bp, Bm, dBp, dBm, Np, Nm, dNp_dd, dNm_dd, kb, y(4), dy(4), cc, dcc
        real(dp) :: L, dL, sa, dsa, w, dw, Pp, dPp, Pm, dPm, Ep, dEp, Em, dEm, Sp, Sm, qp, qm
        ff = F/(R*T)
        ca = c_bulk*exp(xa(IC)); cb = c_bulk*exp(xb(IC))
        call table_values(log(c_bulk) + 0.5_dp*(xa(IC) + xb(IC)), y, dy)
        cc = 1.0_dp/(F*ff)
        L = y(2)*cc; dL = dy(2)*cc
        sa = 1.0_dp - y(3); dsa = -dy(3)
        w = sa*y(4); dw = dsa*y(4) + sa*dy(4)
        Pp = y(3)*L; dPp = dy(3)*L + y(3)*dL
        Pm = sa*L; dPm = dsa*L + sa*dL
        Ep = y(1) - 2.0_dp*Pp*w; dEp = dy(1) - 2.0_dp*(dPp*w + Pp*dw)
        Em = y(1) - 2.0_dp*Pm*(1.0_dp - w); dEm = dy(1) - 2.0_dp*(dPm*(1.0_dp - w) - Pm*dw)
        dph = ff*(xb(IP2) - xa(IP2))
        Bp = bern(dph); Bm = bern(-dph); dBp = bern_p(dph); dBm = bern_p(-dph)
        Sp = Bp*ca - Bm*cb
        Sm = Bm*ca - Bp*cb
        dcc = ca - cb
        Np = gf*(Pp*Sp + Ep*dcc)
        Nm = gf*(Pm*Sm + Em*dcc)
        qp = 0.5_dp*gf*(dPp*Sp + dEp*dcc)               ! through the properties
        qm = 0.5_dp*gf*(dPm*Sm + dEm*dcc)
        dNp_dd = gf*Pp*(dBp*ca + dBm*cb)
        dNm_dd = gf*Pm*(-dBm*ca - dBp*cb)
        kb = gf*kappa_bg
        Fv(1) = Np
        Fv(2) = -gsf*(xb(IP1) - xa(IP1))
        Fv(3) = F*(Np - Nm) - kb*(xb(IP2) - xa(IP2))
        dFa = 0.0_dp; dFb = 0.0_dp
        dFa(1,IC) = gf*(Pp*Bp + Ep)*ca + qp
        dFb(1,IC) = -gf*(Pp*Bm + Ep)*cb + qp
        dFa(1,IP2) = -ff*dNp_dd
        dFb(1,IP2) = ff*dNp_dd
        dFa(2,IP1) = gsf
        dFb(2,IP1) = -gsf
        dFa(3,IC) = F*(dFa(1,IC) - gf*(Pm*Bm + Em)*ca - qm)
        dFb(3,IC) = F*(dFb(1,IC) + gf*(Pm*Bp + Em)*cb - qm)
        dFa(3,IP2) = -F*ff*(dNp_dd - dNm_dd) + kb
        dFb(3,IP2) = F*ff*(dNp_dd - dNm_dd) - kb
    end subroutine table_face

    subroutine track_c()
        !! Keep the highest electrolyte concentration of the output rows, the agglomerates' pores included.
        integer :: j, l
        do j = 1, nj
            c_top = max(c_top, c_bulk*exp(c(IC,j)))
        end do
        if (.not. agglom) return
        do l = 1, nl
            do j = 1, nja
                c_top = max(c_top, c_bulk*exp(xc(NV*(j-1) + IC, l)))
            end do
        end do
    end subroutine track_c

    subroutine lel_assemble(x, xold, dt, Ia)
        !! Residual and blocks (A, B, Dm, G = -R) in the log variables, with the particles at nodes s..nj.
        real(dp), intent(in) :: x(NV,nj), xold(NV,nj), dt, Ia
        real(dp) :: Fv(3,nj-1), dFa(3,NV,nj-1), dFb(3,NV,nj-1), Rr(NV,nj), h, gf, gsf, e, cj, cjo
        real(dp) :: i, di(NV), th, tho
        integer :: j, k, fl
        A = 0.0_dp; B = 0.0_dp; Dm = 0.0_dp; Rr = 0.0_dp
        do k = 1, nj - 1
            h = (dx(k) + dx(k+1))/2.0_dp
            if (k < s) then
                gf = eps_sep/tau_sep/h; gsf = (1.0_dp - eps_sep)*sigma/h
            else
                gf = eps/tortuosity/h; gsf = (1.0_dp - eps)*sigma/h
            end if
            call sg_face(x(:,k), x(:,k+1), gf, gsf, Fv(:,k), dFa(:,:,k), dFb(:,:,k))
        end do
        ! foil face: N+ = I/F, zero electronic current, phi2 = 0 (the gauge)
        Rr(IC,1) = Fv(1,1) - Ia/F
        B(IC,:,1) = dFa(1,:,1); Dm(IC,:,1) = dFb(1,:,1)
        Rr(IP1,1) = x(IP1,2) - x(IP1,1)
        B(IP1,IP1,1) = -1.0_dp; Dm(IP1,IP1,1) = 1.0_dp
        Rr(IP2,1) = x(IP2,1)
        B(IP2,IP2,1) = 1.0_dp
        ! separator, interface and cathode: flux differences (flux fl -> row IC, IP1, IP2) plus storage
        do j = 2, nj - 1
            do fl = 1, 3
                Rr(fl,j) = Fv(fl,j) - Fv(fl,j-1)
                B(fl,:,j) = B(fl,:,j) + dFa(fl,:,j) - dFb(fl,:,j-1)
                Dm(fl,:,j) = Dm(fl,:,j) + dFb(fl,:,j)
                A(fl,:,j) = A(fl,:,j) - dFa(fl,:,j-1)
            end do
            e = eps
            if (j < s) e = eps_sep
            cj = c_bulk*exp(x(IC,j)); cjo = c_bulk*exp(xold(IC,j))
            Rr(IC,j) = Rr(IC,j) + e*dx(j)*(cj - cjo)/dt
            B(IC,IC,j) = B(IC,IC,j) + e*dx(j)*cj/dt
        end do
        ! collector: no salt flux, no ionic current, electronic current I
        Rr(IC,nj) = -Fv(1,nj-1); A(IC,:,nj) = -dFa(1,:,nj-1); B(IC,:,nj) = -dFb(1,:,nj-1)
        Rr(IP1,nj) = Fv(2,nj-1) - Ia; A(IP1,:,nj) = dFa(2,:,nj-1); B(IP1,:,nj) = dFb(2,:,nj-1)
        Rr(IP2,nj) = Fv(3,nj-1); A(IP2,:,nj) = dFa(3,:,nj-1); B(IP2,:,nj) = dFb(3,:,nj-1)
        ! the S column: fixed outside the cathode, the particles at s..nj (the uniform model; with
        ! crystals it stays fixed everywhere and xtal_newton adds the reaction)
        do j = 1, nj
            Rr(ICS,j) = x(ICS,j) - xold(ICS,j)
            B(ICS,:,j) = 0.0_dp
            B(ICS,ICS,j) = 1.0_dp
        end do
        if (crystal .or. agglom) then
            G = -Rr
            return
        end if
        do j = s, nj
            call lrate(x(:,j), i, di)
            Rr(IC,j) = Rr(IC,j) - spec_a*i*dx(j)/F
            B(IC,:,j) = B(IC,:,j) - spec_a*di*dx(j)/F
            Rr(IP1,j) = Rr(IP1,j) + spec_a*i*dx(j)
            B(IP1,:,j) = B(IP1,:,j) + spec_a*di*dx(j)
            Rr(IP2,j) = Rr(IP2,j) - spec_a*i*dx(j)
            B(IP2,:,j) = B(IP2,:,j) - spec_a*di*dx(j)
            th = sigm(x(ICS,j)); tho = sigm(xold(ICS,j))
            Rr(ICS,j) = vf_AM*cs_max()*(th - tho)/dt + spec_a*i/F
            B(ICS,:,j) = spec_a*di/F
            B(ICS,ICS,j) = B(ICS,ICS,j) + vf_AM*cs_max()*th*sigm(-x(ICS,j))/dt
        end do
        G = -Rr
    end subroutine lel_assemble

    real(dp) function lbounded(d)
        !! Newton step length <= 1 limiting |du| <= 1, |dphi| <= 0.1 V and |ds| <= 2 per iteration.
        real(dp), intent(in) :: d(NV,nj)
        real(dp) :: caps(NV), mx
        integer :: k
        caps = [1.0_dp, 0.1_dp, 0.1_dp, 2.0_dp]
        lbounded = 1.0_dp
        do k = 1, NV
            mx = maxval(abs(d(k,:)))
            if (mx > caps(k)) lbounded = min(lbounded, caps(k)/mx)
        end do
    end function lbounded

    real(dp) function phys_update(x, d)
        !! The Newton update in the physical variables: max of e^u |du|, |dphi| and theta(1-theta) |ds|.
        real(dp), intent(in) :: x(NV,nj), d(NV,nj)
        integer :: j
        phys_update = 0.0_dp
        do j = 1, nj
            phys_update = max(phys_update, exp(x(IC,j))*abs(d(IC,j)), abs(d(IP1,j)), abs(d(IP2,j)), &
                              sigm(x(ICS,j))*sigm(-x(ICS,j))*abs(d(ICS,j)))
        end do
    end function phys_update

    logical function converged(upd, prev)
        !! Newton convergence: the update is below newton_tol, or it has stagnated at the round-off
        !! floor (within 1e3*newton_tol and down by less than half since the last iteration).
        real(dp), intent(in) :: upd, prev
        converged = upd <= newton_tol .or. (upd <= 1.0e3_dp*newton_tol .and. upd >= 0.5_dp*prev)
    end function converged

    subroutine equilibrate()
        !! Scale every equation by the largest entry of its row in B (the solution is unchanged).
        integer :: j, r
        real(dp) :: sc
        do j = 1, nj
            do r = 1, NV
                sc = maxval(abs(B(r,:,j)))
                if (sc == 0.0_dp) sc = 1.0_dp
                A(r,:,j) = A(r,:,j)/sc
                B(r,:,j) = B(r,:,j)/sc
                Dm(r,:,j) = Dm(r,:,j)/sc
                G(r,j) = G(r,j)/sc
            end do
        end do
    end subroutine equilibrate

    subroutine newton_step(h, ok)
        !! One backward-Euler step of length h in the log variables; c is updated on success.
        real(dp), intent(in) :: h
        logical, intent(out) :: ok
        real(dp) :: c_old(NV,nj), lam, upd, prev, raw
        integer :: k, st
        if (crystal) then
            call xtal_newton(h, ok)
            return
        end if
        if (agglom) then
            call agg_newton(h, ok)
            return
        end if
        c_old = c
        ok = .false.
        prev = huge(1.0_dp)
        do k = 1, newton_max_iter
            call lel_assemble(c, c_old, h, i_app)
            call equilibrate()
            call band_solve(NV, nj, A, B, Dm, G, dc, st)
            if (st /= BAND_OK) exit
            lam = lbounded(dc)
            raw = maxval(abs(dc))
            c = c + lam*dc
            upd = phys_update(c, dc)
            if (.not. ieee_is_finite(raw) .or. raw > 1.0e3_dp) exit
            if (lam == 1.0_dp .and. converged(upd, prev)) then
                ok = .true.
                return
            end if
            prev = upd
        end do
        c = c_old
    end subroutine newton_step

    ! =============================== configurable output (#22; see output.py in Python) ===============================
    subroutine split_words(text, words, n)
        !! The comma- or blank-separated words of text.
        character(len=*), intent(in) :: text
        character(len=64), intent(out) :: words(:)
        integer, intent(out) :: n
        character(len=len(text)) :: t
        integer :: i, j
        t = text
        do i = 1, len(t)
            if (t(i:i) == ',') t(i:i) = ' '
        end do
        n = 0
        i = 1
        do while (i <= len_trim(t))
            if (t(i:i) == ' ') then
                i = i + 1
                cycle
            end if
            j = i
            do while (j <= len_trim(t))
                if (t(j:j) == ' ') exit
                j = j + 1
            end do
            n = n + 1
            if (n > size(words)) call output_error('too many names in a list: '//trim(text))
            words(n) = t(i:j-1)
            i = j
        end do
    end subroutine split_words

    subroutine output_setup()
        !! Parse columns, profile_vars and profile_times; open the profile file; node positions.
        character(len=64) :: words(64)
        character(len=16), parameter :: pv_names(5) = [character(len=16) :: 'c', 'phi1', 'phi2', 'theta', 'theta_surf']
        integer :: n, i, k, npv_avail, ncol_avail
        real(dp) :: ts
        logical :: found
        ncol_avail = 9
        if (crystal .or. agglom) ncol_avail = 13
        use_columns = len_trim(columns) > 0
        col_keep = .false.
        col_keep(1) = .true.                            ! the time always (the state too)
        if (use_columns) then
            call split_words(columns, words, n)
            do i = 1, n
                found = .false.
                do k = 1, ncol_avail
                    if (lower(trim(words(i))) == lower(trim(col_names(k)))) then
                        col_keep(k) = .true.; found = .true.
                    end if
                end do
                if (.not. found) call output_error('unknown output column '''//trim(words(i))//'''')
            end do
        end if
        col_keep(ncol_avail+1:) = .false.
        n_rows = 0; last_prof = -1; npt = 0; ipt = 1
        if (len_trim(profile_file) == 0) return
        npv_avail = 4
        if (crystal .or. agglom) npv_avail = 5
        pv_on = .false.
        if (len_trim(profile_vars) == 0) then
            pv_on(1:npv_avail) = .true.
        else
            call split_words(profile_vars, words, n)
            do i = 1, n
                found = .false.
                do k = 1, npv_avail
                    if (lower(trim(words(i))) == trim(pv_names(k))) then
                        pv_on(k) = .true.; found = .true.
                    end if
                end do
                if (.not. found) call output_error('unknown profile variable '''//trim(words(i))//'''')
            end do
        end if
        call split_words(profile_times, words, n)
        allocate(ptimes(max(n, 1)))
        do i = 1, n
            read(words(i), *) ptimes(i)
        end do
        npt = n
        do i = 2, npt                                  ! sorted
            ts = ptimes(i); k = i - 1
            do while (k >= 1)
                if (ptimes(k) <= ts) exit
                ptimes(k+1) = ptimes(k); k = k - 1
            end do
            ptimes(k+1) = ts
        end do
        open(newunit=pfu, file=trim(profile_file), status='replace', action='write')
        write(pfu,'(A15,1X,A15)', advance='no') 'Time', 'x'
        do k = 1, 5
            if (pv_on(k)) write(pfu,'(1X,A15)', advance='no') trim(pv_names(k))
        end do
        write(pfu,'(A)') ''
        write(pfu,'(A15,1X,A15)', advance='no') 'hours', 'um'
        do k = 1, 5
            if (.not. pv_on(k)) cycle
            select case (k)
            case (1); write(pfu,'(1X,A15)', advance='no') 'mol/cm3'
            case (2, 3); write(pfu,'(1X,A15)', advance='no') 'V'
            case default; write(pfu,'(1X,A15)', advance='no') '-'
            end select
        end do
        write(pfu,'(A)') ''
    end subroutine output_setup

    subroutine profile_hook()
        !! After an output row: a profile with every profile_every-th row and at the first row at or after each of
        !! profile_times (the last row's is written after the run, if not already).
        logical :: due
        integer :: i
        if (len_trim(profile_file) == 0) return
        i = n_rows
        n_rows = n_rows + 1
        due = profile_every > 0
        if (due) due = mod(i, profile_every) == 0
        do while (ipt <= npt)
            if (time < ptimes(ipt)*(1.0_dp - 1.0e-12_dp)) exit
            ipt = ipt + 1
            due = .true.
        end do
        if (due) then
            call write_profile()
            last_prof = i
        end if
    end subroutine profile_hook

    subroutine write_profile()
        !! One profile: a row per node with the time [h], x [um] and the chosen variables (NaN where absent).
        real(dp) :: v(5), shift, nan, vtot, ms
        integer :: j, k, l, q
        nan = ieee_value(1.0_dp, ieee_quiet_nan)
        shift = c(IP1,nj) - cell_voltage()             ! the foil reference
        if (agglom) cag = reshape(xc, [NV, nja, nl])
        do j = 1, nj
            v = nan
            v(1) = c_bulk*exp(c(IC,j))
            if (j >= s) v(2) = c(IP1,j) - shift
            v(3) = c(IP2,j) - shift
            if (crystal .or. agglom) then
                l = j - s
                if (l >= 1 .and. l <= nl) then
                    vtot = 0.0_dp; ms = 0.0_dp
                    if (crystal) then
                        do q = 1, nj_crystal
                            vtot = vtot + xtal_V(q)
                            ms = ms + xtal_V(q)*sigm(xc(q,l))
                        end do
                        v(5) = sigm(xc(nj_crystal,l))
                    else
                        do q = 1, nja
                            vtot = vtot + ag_dV(q)
                            ms = ms + ag_dV(q)*sigm(cag(ICS,q,l))
                        end do
                        v(5) = sigm(cag(ICS,nja,l))
                    end if
                    v(4) = ms/vtot
                end if
            else if (j >= s) then
                v(4) = sigm(c(ICS,j))
            end if
            write(pfu,'(ES15.7,1X,ES15.7)', advance='no') time/3600.0_dp, xpos(j)*1.0e4_dp
            do k = 1, 5
                if (pv_on(k)) write(pfu,'(1X,ES15.7)', advance='no') v(k)
            end do
            write(pfu,'(A)') ''
        end do
    end subroutine write_profile

    subroutine output_finish()
        !! The last row's profile, if not already written; close the profile file.
        if (len_trim(profile_file) == 0) return
        if (last_prof /= n_rows - 1) call write_profile()
        close(pfu)
    end subroutine output_finish

    subroutine write_columns(header, vals, st, step)
        !! The time series with the chosen columns: the state A5, Time and Voltage F12.5, Step I15, others ES15.5.
        logical, intent(in) :: header
        real(dp), intent(in) :: vals(13)
        character(len=1), intent(in) :: st
        integer, intent(in) :: step
        integer :: k
        if (header) then
            write(ounit,'(A5)', advance='no') 'State'
            do k = 1, 13
                if (.not. col_keep(k)) cycle
                if (k <= 2) then
                    write(ounit,'(1X,A12)', advance='no') trim(col_names(k))
                else
                    write(ounit,'(1X,A15)', advance='no') trim(col_names(k))
                end if
            end do
            write(ounit,'(A)') ''
            write(ounit,'(A5)', advance='no') 'CDR'
            do k = 1, 13
                if (.not. col_keep(k)) cycle
                if (k <= 2) then
                    write(ounit,'(1X,A12)', advance='no') trim(col_units(k))
                else
                    write(ounit,'(1X,A15)', advance='no') trim(col_units(k))
                end if
            end do
            write(ounit,'(A)') ''
        end if
        write(ounit,'(A5)', advance='no') st
        do k = 1, 13
            if (.not. col_keep(k)) cycle
            if (k <= 2) then
                write(ounit,'(1X,F12.5)', advance='no') vals(k)
            else if (k == 8) then
                write(ounit,'(1X,I15)', advance='no') step
            else
                write(ounit,'(1X,ES15.5)', advance='no') vals(k)
            end if
        end do
        write(ounit,'(A)') ''
    end subroutine write_columns

    subroutine output_error(msg)
        character(len=*), intent(in) :: msg
        write(error_unit,'(A)') msg
        error stop 2
    end subroutine output_error

    ! =============================== restart files (#23; see restart.py in Python) ===============================
    subroutine write_restart(path)
        !! The state, time, capacity and last current, 17 significant digits (exact round trip).
        character(len=*), intent(in) :: path
        integer :: u, j, v, l
        open(newunit=u, file=path, status='replace', action='write')
        write(u,'(A)') '# lfp-model restart 1'
        write(u,'(A)') 'model '//trim(particle_model)
        write(u,'(A,ES24.16E3)') 't ', time
        write(u,'(A,ES24.16E3)') 'mAhg ', mAhg
        write(u,'(A,ES24.16E3)') 'I ', i_app
        write(u,'(A,I0,A,I0)') 'array c ', nj, ' ', NV
        do j = 1, nj
            do v = 1, NV
                write(u,'(ES24.16E3)') c(v,j)
            end do
        end do
        if (crystal .or. agglom) then
            write(u,'(A,I0,A,I0)') 'array xc ', nl, ' ', nxc
            do l = 1, nl
                do v = 1, nxc
                    write(u,'(ES24.16E3)') xc(v,l)
                end do
            end do
        end if
        close(u)
    end subroutine write_restart

    subroutine read_restart(path)
        !! Start from a restart file: its state, time, capacity and current; the model and sizes must match.
        character(len=*), intent(in) :: path
        character(len=1024) :: line
        character(len=64) :: word, name, model
        integer :: u, ios, n, m, j, v, l
        logical :: got_c, got_xc
        real(dp) :: val
        open(newunit=u, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) call restart_error('cannot read '//path)
        read(u,'(A)', iostat=ios) line
        if (ios /= 0 .or. trim(line) /= '# lfp-model restart 1') call restart_error(path//': not a restart file of this model')
        model = ''; got_c = .false.; got_xc = .false.
        do
            read(u,'(A)', iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            read(line,*) word
            select case (trim(word))
            case ('model')
                read(line,*) word, model
                if (trim(model) /= trim(particle_model)) call restart_error('restart file does not match the input: model ' &
                    //trim(model)//', input '//trim(particle_model))
            case ('t')
                read(line,*) word, val; time = val
            case ('mAhg')
                read(line,*) word, val; mAhg = val
            case ('I')
                read(line,*) word, val; I_restart = val
            case ('array')
                read(line,*) word, name, n, m
                if (trim(name) == 'c') then
                    if (n /= nj .or. m /= NV) call restart_error('restart file does not match the input: array c')
                    read(u,*) ((c(v,j), v = 1, NV), j = 1, nj)
                    got_c = .true.
                else if (trim(name) == 'xc') then
                    if (n /= nl .or. m /= nxc) call restart_error('restart file does not match the input: array xc')
                    read(u,*) ((xc(v,l), v = 1, nxc), l = 1, nl)
                    got_xc = .true.
                end if
            end select
        end do
        close(u)
        if (len_trim(model) == 0 .or. .not. got_c .or. ((crystal .or. agglom) .and. .not. got_xc)) &
            call restart_error('restart file does not match the input: missing entries')
        restarted = .true.
    end subroutine read_restart

    subroutine restart_error(msg)
        character(len=*), intent(in) :: msg
        write(error_unit,'(A)') msg
        error stop 2
    end subroutine restart_error

    ! =============================== agglomerate model (docs/model.md section 13) ===============================
    subroutine agg_setup()
        !! Validate the agglomerate inputs and build the radial grid (see agglomerate.py in Python): spherical
        !! finite volumes with zero-volume center and surface nodes; one agglomerate per cathode volume, electrode
        !! nodes s+1 .. nj-1. The state is held in xc (NV*nja rows); cag is its (NV, nja, nl) working copy.
        real(dp) :: hr, tau_a, sig_a, r_W, r_E, rf, pi
        integer :: j
        character(len=16) :: buf
        if (faithful) then
            write(error_unit,'(A)') 'particle_model=''agglomerate'' needs mode=''corrected'''
            error stop 2
        end if
        if (nja < 4) then
            write(buf,'(I0)') nja
            write(error_unit,'(A)') 'nja must be at least 4, got '//trim(buf)
            error stop 2
        end if
        ag_v = vf_AM/(1.0_dp - eps_agg)
        if (eps + ag_v > 1.0_dp + 1.0e-12_dp) then
            write(error_unit,'(A)') 'porosity + agglomerate volume fraction exceed 1'
            error stop 2
        end if
        ag_s = 3.0_dp*ag_v/R_agg
        ag_ax = 3.0_dp*(1.0_dp - eps_agg)/R_p
        tau_a = tau_agg
        if (tau_a <= 0.0_dp) tau_a = eps_agg**(-0.5_dp)
        sig_a = sigma_agg
        if (sig_a <= 0.0_dp) sig_a = sigma
        pi = acos(-1.0_dp)
        nl = nj - 1 - s
        nxc = NV*nja
        allocate(ag_r(nja), ag_dr(nja), ag_dV(nja), ag_area(nja-1), ag_g(nja-1), ag_gs(nja-1))
        hr = R_agg/real(nja - 2, dp)
        ag_r = 0.0_dp
        do j = 2, nja - 1
            ag_r(j) = hr*real(j - 1, dp) - hr/2.0_dp
        end do
        ag_r(nja) = R_agg
        ag_dr = 0.0_dp; ag_dr(2:nja-1) = hr
        do j = 1, nja
            r_W = ag_r(j) - ag_dr(j)/2.0_dp; r_E = ag_r(j) + ag_dr(j)/2.0_dp
            if (j == 1) then
                r_W = 0.0_dp; r_E = 0.0_dp
            end if
            if (j == nja) then
                r_W = R_agg; r_E = R_agg
            end if
            ag_dV(j) = 4.0_dp*pi/3.0_dp*(r_E**3 - r_W**3)
        end do
        do j = 1, nja - 1                          ! face j joins nodes j and j+1
            rf = ag_r(j) + ag_dr(j)/2.0_dp
            if (j == 1) rf = 0.0_dp
            ag_area(j) = 4.0_dp*pi*rf**2
            ag_g(j) = eps_agg/tau_a/((ag_dr(j) + ag_dr(j+1))/2.0_dp)
            ag_gs(j) = (1.0_dp - eps_agg)*sig_a/((ag_dr(j) + ag_dr(j+1))/2.0_dp)
        end do
        allocate(cag(NV,nja,nl), ag_A(NV,NV,nja*nl), ag_B(NV,NV,nja*nl), ag_D(NV,NV,nja*nl), ag_rhs(NV,nja*nl))
    end subroutine agg_setup

    subroutine agg_assemble(h, cold)
        !! Stacked blocks ag_A, ag_B, ag_D and G = -R (ag_rhs) of every agglomerate; surface values from c.
        real(dp), intent(in) :: h, cold(NV,nja,nl)
        real(dp) :: Fv(3,nja-1), dFa(3,NV,nja-1), dFb(3,NV,nja-1), Rr(NV), i, di(NV), V, cj, cjo, th, tho, csm
        integer :: l, j, k, q, col, fl
        csm = cs_max()
        do l = 1, nl
            do k = 1, nja - 1
                call sg_face(cag(:,k,l), cag(:,k+1,l), ag_g(k), ag_gs(k), Fv(:,k), dFa(:,:,k), dFb(:,:,k))
            end do
            do j = 1, nja
                q = (l - 1)*nja + j
                ag_A(:,:,q) = 0.0_dp; ag_B(:,:,q) = 0.0_dp; ag_D(:,:,q) = 0.0_dp; Rr = 0.0_dp
                call lrate(cag(:,j,l), i, di)
                if (j == 1) then
                    do col = IC, IP2                  ! center: zero gradient
                        Rr(col) = cag(col,2,l) - cag(col,1,l)
                        ag_B(col,col,q) = -1.0_dp; ag_D(col,col,q) = 1.0_dp
                    end do
                else if (j == nja) then
                    do col = IC, IP2                  ! surface: the electrode's u, phi1, phi2
                        Rr(col) = cag(col,nja,l) - c(col, s + l)
                        ag_B(col,col,q) = 1.0_dp
                    end do
                else
                    V = ag_dV(j)
                    do fl = 1, 3
                        Rr(fl) = ag_area(j)*Fv(fl,j) - ag_area(j-1)*Fv(fl,j-1)
                        ag_B(fl,:,q) = ag_area(j)*dFa(fl,:,j) - ag_area(j-1)*dFb(fl,:,j-1)
                        ag_D(fl,:,q) = ag_area(j)*dFb(fl,:,j)
                        ag_A(fl,:,q) = -ag_area(j-1)*dFa(fl,:,j-1)
                    end do
                    cj = c_bulk*exp(cag(IC,j,l)); cjo = c_bulk*exp(cold(IC,j,l))
                    Rr(IC) = Rr(IC) + eps_agg*V*(cj - cjo)/h - ag_ax*i*V/F
                    ag_B(IC,IC,q) = ag_B(IC,IC,q) + eps_agg*V*cj/h
                    ag_B(IC,:,q) = ag_B(IC,:,q) - ag_ax*di*V/F
                    Rr(IP1) = Rr(IP1) + ag_ax*i*V
                    ag_B(IP1,:,q) = ag_B(IP1,:,q) + ag_ax*di*V
                    Rr(IP2) = Rr(IP2) - ag_ax*i*V
                    ag_B(IP2,:,q) = ag_B(IP2,:,q) - ag_ax*di*V
                end if
                ! crystals, every node: (1 - eps_agg) cs_max dtheta/dt = -a_x i/F
                th = sigm(cag(ICS,j,l)); tho = sigm(cold(ICS,j,l))
                Rr(ICS) = (1.0_dp - eps_agg)*csm*(th - tho)/h + ag_ax*i/F
                ag_B(ICS,:,q) = ag_ax*di/F
                ag_B(ICS,ICS,q) = ag_B(ICS,ICS,q) + (1.0_dp - eps_agg)*csm*th*sigm(-cag(ICS,j,l))/h
                ag_rhs(:,q) = -Rr
            end do
        end do
    end subroutine agg_assemble

    subroutine agg_surface(l, qv, Jq)
        !! Flux into agglomerate l through r = R: q = (N+, i1, i2), and dq/dx at nodes nja-1 and nja.
        integer, intent(in) :: l
        real(dp), intent(out) :: qv(3), Jq(3, 2*NV)
        real(dp) :: Fv(3), dFa(3,NV), dFb(3,NV)
        call sg_face(cag(:,nja-1,l), cag(:,nja,l), ag_g(nja-1), ag_gs(nja-1), Fv, dFa, dFb)
        qv = -Fv
        Jq(:,1:NV) = -dFa
        Jq(:,NV+1:2*NV) = -dFb
    end subroutine agg_surface

    subroutine agg_newton(h, ok)
        !! One backward-Euler step of length h for both scales, by the condensed Newton iteration (see
        !! AgglomerateModel.newton_step in Python): each iteration factors the stacked agglomerate systems once,
        !! solves them for the update and the three surface responses, folds them into the electrode's diagonal
        !! blocks, solves the electrode, and back-substitutes. c and xc are updated on success.
        real(dp), intent(in) :: h
        logical, intent(out) :: ok
        real(dp) :: c_old(NV,nj), cag_old(NV,nja,nl), lam, sc, w, upd, prev, raw, mx, th
        real(dp) :: x0(NV,nja*nl), Z(NV,nja*nl,3), E(NV,nja*nl), qv(3), Jq(3,2*NV), dca(NV,nja,nl), Zl(2*NV,3)
        real(dp) :: x0l(2*NV), rsurf(3,nl), caps(NV)
        type(band_factorization) :: fac
        integer :: it, st, k, q, r, l, j, col, nq
        nq = nja*nl
        caps = [1.0_dp, 0.1_dp, 0.1_dp, 2.0_dp]
        cag = reshape(xc, [NV, nja, nl])
        c_old = c; cag_old = cag
        ok = .false.
        prev = huge(1.0_dp)
        do it = 1, newton_max_iter
            ! ---- agglomerates: factor once, solve for the update and the three surface responses ----
            call agg_assemble(h, cag_old)
            do q = 1, nq
                do r = 1, NV
                    sc = maxval(abs(ag_B(r,:,q)))
                    if (sc == 0.0_dp) sc = 1.0_dp
                    ag_A(r,:,q) = ag_A(r,:,q)/sc; ag_B(r,:,q) = ag_B(r,:,q)/sc; ag_D(r,:,q) = ag_D(r,:,q)/sc
                    ag_rhs(r,q) = ag_rhs(r,q)/sc
                    if (mod(q, nja) == 0 .and. r <= IP2) rsurf(r, q/nja) = 1.0_dp/sc
                end do
            end do
            call band_factor(NV, nq, ag_A, ag_B, ag_D, fac)
            if (fac%status /= BAND_OK) exit
            call band_factor_solve(fac, ag_rhs, x0, st)
            if (st /= BAND_OK) exit
            do col = 1, 3
                E = 0.0_dp
                do l = 1, nl
                    E(col, l*nja) = rsurf(col, l)
                end do
                call band_factor_solve(fac, E, Z(:,:,col), st)
                if (st /= BAND_OK) exit
            end do
            if (st /= BAND_OK) exit
            ! ---- electrode with the condensed agglomerate sources: R_e + w q ----
            call lel_assemble(c, c_old, h, i_app)
            do l = 1, nl
                j = s + l
                w = ag_s*dx(j)
                call agg_surface(l, qv, Jq)
                x0l(1:NV) = x0(:, l*nja - 1); x0l(NV+1:2*NV) = x0(:, l*nja)
                do col = 1, 3
                    Zl(1:NV, col) = Z(:, l*nja - 1, col); Zl(NV+1:2*NV, col) = Z(:, l*nja, col)
                end do
                G(1:3, j) = G(1:3, j) - w*qv - w*matmul(Jq, x0l)
                B(1:3, 1:3, j) = B(1:3, 1:3, j) + w*matmul(Jq, Zl)
            end do
            call equilibrate()
            call band_solve(NV, nj, A, B, Dm, G, dc, st)
            if (st /= BAND_OK) exit
            do l = 1, nl
                j = s + l
                do k = 1, nja
                    q = (l - 1)*nja + k
                    dca(:,k,l) = x0(:,q) + Z(:,q,1)*dc(IC,j) + Z(:,q,2)*dc(IP1,j) + Z(:,q,3)*dc(IP2,j)
                end do
            end do
            lam = lbounded(dc)
            do k = 1, NV
                mx = maxval(abs(dca(k,:,:)))
                if (mx > caps(k)) lam = min(lam, caps(k)/mx)
            end do
            ! divergence is judged on the damped electrode update: near theta = 0 or 1 a linearized log-odds
            ! update of the agglomerates is legitimately huge, and through the condensation it also inflates
            ! the undamped electrode update; the step limit scales both down
            raw = lam*maxval(abs(dc))
            c = c + lam*dc
            cag = cag + lam*dca
            upd = 0.0_dp
            do j = 1, nj
                upd = max(upd, exp(c(IC,j))*abs(dc(IC,j)), abs(dc(IP1,j)), abs(dc(IP2,j)))
            end do
            do l = 1, nl
                do k = 1, nja
                    th = sigm(cag(ICS,k,l))
                    upd = max(upd, exp(cag(IC,k,l))*abs(dca(IC,k,l)), abs(dca(IP1,k,l)), abs(dca(IP2,k,l)), &
                              th*sigm(-cag(ICS,k,l))*abs(dca(ICS,k,l)))
                end do
            end do
            if (.not. ieee_is_finite(raw) .or. raw > 1.0e3_dp) exit
            if (lam == 1.0_dp .and. converged(upd, prev)) then
                xc = reshape(cag, [nxc, nl])
                ok = .true.
                return
            end if
            prev = upd
        end do
        c = c_old
        cag = cag_old
        xc = reshape(cag, [nxc, nl])
    end subroutine agg_newton

    subroutine xtal_rows(l, dt, xcold, Rc, Bc, Dc_, Ac)
        !! Crystal l's rows without the reaction (diffusion_rows in Python): storage plus the net outward
        !! diffusive flux of each control volume, and the tridiagonal dR/ds.
        integer, intent(in) :: l
        real(dp), intent(in) :: dt, xcold(nj_crystal)
        real(dp), intent(out) :: Rc(nj_crystal), Bc(nj_crystal), Dc_(nj_crystal), Ac(nj_crystal)
        real(dp) :: th(nj_crystal), dth(nj_crystal), gx(nj_crystal-1), Jf(nj_crystal-1), csm
        integer :: q, nc
        nc = nj_crystal
        csm = cs_max()
        do q = 1, nc
            th(q) = sigm(xc(q,l))
            dth(q) = th(q)*sigm(-xc(q,l))
            Rc(q) = csm*xtal_V(q)*(th(q) - sigm(xcold(q)))/dt
            Bc(q) = csm*xtal_V(q)*dth(q)/dt
        end do
        do q = 1, nc - 1
            gx(q) = D_c*csm*xtal_A(q)/xtal_h
            Jf(q) = -gx(q)*(th(q+1) - th(q))
        end do
        Dc_ = 0.0_dp; Ac = 0.0_dp
        do q = 1, nc - 1
            Rc(q) = Rc(q) + Jf(q)
            Bc(q) = Bc(q) + gx(q)*dth(q)
            Dc_(q) = -gx(q)*dth(q+1)
        end do
        do q = 2, nc
            Rc(q) = Rc(q) - Jf(q-1)
            Bc(q) = Bc(q) + gx(q-1)*dth(q)
            Ac(q) = -gx(q-1)*dth(q-1)
        end do
    end subroutine xtal_rows

    subroutine xtal_newton(h, ok)
        !! One backward-Euler step with crystals, solved by the condensed Newton iteration (see
        !! CrystalModel.newton_step in Python): each iteration solves the stacked crystal systems for the
        !! update and the three surface responses to the electrode's (u, phi1, phi2), folds them into the
        !! electrode's diagonal blocks, solves the electrode, and back-substitutes. c and xc are updated
        !! on success.
        real(dp), intent(in) :: h
        logical, intent(out) :: ok
        integer :: nc, ntot, k, l, j, q, kk, fl, st
        real(dp) :: c_old(NV,nj), xc_old(nj_crystal,nl), lam, upd, prev, raw, mx, th
        real(dp) :: gcpl(3,nl)
        real(dp) :: A1(1,1,nj_crystal*nl), B1(1,1,nj_crystal*nl), D1(1,1,nj_crystal*nl)
        real(dp) :: rhs(1,nj_crystal*nl,0:3), sol(1,nj_crystal*nl,0:3), dxc(nj_crystal,nl)
        nc = nj_crystal
        ntot = nc*nl
        c_old = c
        xc_old = xc
        ok = .false.
        prev = huge(1.0_dp)
        do k = 1, newton_max_iter
            call lel_assemble(c, c_old, h, i_app)
            call assemble_crystals(h, xc_old, A1, B1, D1, rhs, gcpl)
            do kk = 0, 3
                call band_solve(1, ntot, A1, B1, D1, rhs(:,:,kk), sol(:,:,kk), st)
                if (st /= BAND_OK) exit
            end do
            if (st /= BAND_OK) exit
            ! condense the crystals into the electrode's diagonal blocks
            do l = 1, nl
                j = s + l
                do fl = 1, 3
                    do kk = 1, 3
                        B(fl,kk,j) = B(fl,kk,j) + gcpl(fl,l)*sol(1,l*nc,kk)
                    end do
                    G(fl,j) = G(fl,j) - gcpl(fl,l)*sol(1,l*nc,0)
                end do
            end do
            call equilibrate()
            call band_solve(NV, nj, A, B, Dm, G, dc, st)
            if (st /= BAND_OK) exit
            do l = 1, nl
                j = s + l
                do q = 1, nc
                    dxc(q,l) = sol(1,(l-1)*nc+q,0) + sol(1,(l-1)*nc+q,1)*dc(1,j) &
                               + sol(1,(l-1)*nc+q,2)*dc(2,j) + sol(1,(l-1)*nc+q,3)*dc(3,j)
                end do
            end do
            lam = lbounded(dc)
            mx = maxval(abs(dxc))
            if (mx > 2.0_dp) lam = min(lam, 2.0_dp/mx)
            ! divergence is judged on the damped electrode update: near theta = 0 or 1 a linearized
            ! log-odds update of the crystals is legitimately huge, and through the condensation it also
            ! inflates the undamped electrode update; the step limit scales both down
            raw = lam*maxval(abs(dc))
            c = c + lam*dc
            xc = xc + lam*dxc
            upd = 0.0_dp
            do j = 1, nj
                upd = max(upd, exp(c(IC,j))*abs(dc(IC,j)), abs(dc(IP1,j)), abs(dc(IP2,j)))
            end do
            do l = 1, nl
                do q = 1, nc
                    th = sigm(xc(q,l))
                    upd = max(upd, th*sigm(-xc(q,l))*abs(dxc(q,l)))
                end do
            end do
            if (.not. ieee_is_finite(raw) .or. raw > 1.0e3_dp) exit
            if (lam == 1.0_dp .and. converged(upd, prev)) then
                ok = .true.
                return
            end if
            prev = upd
        end do
        c = c_old
        xc = xc_old
    end subroutine xtal_newton

    subroutine assemble_crystals(h, xc_old, A1, B1, D1, rhs, gcpl)
        !! The crystals' rows, stacked into one tridiagonal system (A1, B1, D1) with four right-hand sides: the update
        !! and the responses to u, phi1 and phi2. The surface reaction also enters the electrode's B and G;
        !! gcpl = d(electrode rows)/d(surface s).
        real(dp), intent(in) :: h, xc_old(nj_crystal,nl)
        real(dp), intent(out) :: A1(1,1,nj_crystal*nl), B1(1,1,nj_crystal*nl), D1(1,1,nj_crystal*nl)
        real(dp), intent(out) :: rhs(1,nj_crystal*nl,0:3), gcpl(3,nl)
        integer :: nc, l, j, q, kk, fl
        real(dp) :: y(NV), i, di(NV), w, sgn(3), Jce(3,nl), sc
        real(dp) :: Rc(nj_crystal), Bc(nj_crystal), Dq(nj_crystal), Aq(nj_crystal)
        nc = nj_crystal
        sgn = [-1.0_dp/F, 1.0_dp, -1.0_dp]           ! reaction sign in rows IC, IP1, IP2
        rhs = 0.0_dp
        do l = 1, nl
            j = s + l
            y = c(:,j)
            y(ICS) = xc(nc,l)
            call lrate(y, i, di)
            w = a_x*dx(j)
            do fl = 1, 3
                G(fl,j) = G(fl,j) - (w*i)*sgn(fl)
                B(fl,1:3,j) = B(fl,1:3,j) + (w*sgn(fl))*di(1:3)
                gcpl(fl,l) = (w*di(ICS))*sgn(fl)
                Jce(fl,l) = xtal_AR*di(fl)/F
            end do
            call xtal_rows(l, h, xc_old(:,l), Rc, Bc, Dq, Aq)
            Rc(nc) = Rc(nc) + xtal_AR*i/F
            Bc(nc) = Bc(nc) + xtal_AR*di(ICS)/F
            do q = 1, nc
                sc = abs(Bc(q))
                if (sc == 0.0_dp) sc = 1.0_dp
                A1(1,1,(l-1)*nc+q) = Aq(q)/sc
                B1(1,1,(l-1)*nc+q) = Bc(q)/sc
                D1(1,1,(l-1)*nc+q) = Dq(q)/sc
                rhs(1,(l-1)*nc+q,0) = -Rc(q)/sc
                if (q == nc) then
                    do kk = 1, 3
                        rhs(1,(l-1)*nc+q,kk) = -Jce(kk,l)/sc
                    end do
                end if
            end do
        end do
    end subroutine assemble_crystals

    subroutine advance(dt, t_done, stopped, ok, check, vlo, vhi)
        !! Advance by dt at the current i_app. Newton failures halve the sub-step (down to 1e-10 s, at
        !! most 200 times per step; after each success it doubles again); with `check`, a sub-step that
        !! crosses a voltage cutoff by more than 0.1 mV is halved, so the step ends within 0.1 mV of the
        !! cutoff (see driver.advance in Python). A cc discharge ends at vlo, a charge at vhi. On giving up
        !! (ok = .false.), c is the last converged sub-step and t_done the time advanced to it.
        real(dp), intent(in) :: dt, vlo, vhi
        logical, intent(in) :: check
        real(dp), intent(out) :: t_done
        logical, intent(out) :: stopped, ok
        real(dp), parameter :: min_dt = 1.0e-10_dp, event_dv = 1.0e-4_dp, event_min_dt = 1.0e-12_dp
        integer, parameter :: max_failures = 200
        real(dp) :: hh, vv, mg, c_save(NV,nj)
        real(dp) :: xc_save(nxc,nl)
        integer :: failures
        logical :: good
        t_done = 0.0_dp
        hh = dt
        failures = 0
        stopped = .false.
        ok = .true.
        do while (t_done < dt)
            hh = min(hh, dt - t_done)
            c_save = c
            xc_save = xc
            call newton_step(hh, good)
            if (.not. good) then
                failures = failures + 1
                if (hh/2 < min_dt .or. failures >= max_failures) then
                    ok = .false.
                    c = c_save
                    xc = xc_save
                    return
                end if
                hh = hh/2
                cycle
            end if
            if (check) then
                vv = cell_voltage()
                if (i_app > 0) then
                    mg = vv - vlo
                else if (i_app < 0) then
                    mg = vhi - vv
                else
                    mg = min(vv - vlo, vhi - vv)
                end if
                if (mg < 0.0_dp) then
                    if (mg < -event_dv .and. hh/2 >= event_min_dt) then
                        c = c_save
                        xc = xc_save
                        hh = hh/2
                        cycle
                    end if
                    t_done = t_done + hh
                    stopped = .true.
                    return
                end if
            end if
            t_done = t_done + hh
            hh = 2.0_dp*hh
        end do
    end subroutine advance

    character(len=32) function limit_reason()
        !! The physical limit the state has reached, reported as the exit reason when a step cannot be
        !! solved: electrolyte below 1e-3*c_bulk anywhere, or particles within 1e-3 of full or empty.
        real(dp) :: cmin, thmin, thmax
        cmin = c_bulk*exp(minval(c(IC,:)))
        if (crystal) then                        ! the crystal surfaces, where the reaction is
            thmin = sigm(minval(xc(nj_crystal,:)))
            thmax = sigm(maxval(xc(nj_crystal,:)))
        else if (agglom) then                    ! the agglomerates' pores and crystals
            cag = reshape(xc, [NV, nja, nl])
            cmin = min(cmin, c_bulk*exp(minval(cag(IC,:,:))))
            thmin = sigm(minval(cag(ICS,:,:)))
            thmax = sigm(maxval(cag(ICS,:,:)))
        else
            thmin = sigm(minval(c(ICS,s:nj)))
            thmax = sigm(maxval(c(ICS,s:nj)))
        end if
        if (cmin < 1.0e-3_dp*c_bulk) then
            limit_reason = 'electrolyte_depleted'
        else if (thmax > 1.0_dp - 1.0e-3_dp) then
            limit_reason = 'particles_full'
        else if (thmin < 1.0e-3_dp) then
            limit_reason = 'particles_empty'
        else
            limit_reason = 'solver_fail'
        end if
    end function limit_reason

    real(dp) function c_foil()
        !! Electrolyte concentration at the foil (corrected mode stores u = ln(c/c_bulk)).
        if (faithful) then
            c_foil = c(IC,1)
        else
            c_foil = c_bulk*exp(c(IC,1))
        end if
    end function c_foil

    ! =============================== assembly ===============================
    subroutine face_coeffs(e, dcat, ucat, dan, uan, cface, gphi2, dd, ff)
        !! Cation-flux (row 1) and ionic-current (row 3) coefficients of one face.
        real(dp), intent(in) :: e, dcat, ucat, dan, uan, cface, gphi2
        real(dp), intent(inout) :: dd(NV,NV), ff(NV,NV)
        real(dp) :: k
        k = z_plus**2*ucat + z_minus**2*uan
        dd(IC,IC)   = -(e*dcat)
        ff(IC,IC)   = -(e*z_plus*ucat*F*gphi2)
        dd(IC,IP2)  = -(e*z_plus*ucat*F*cface)
        dd(IP2,IC)  = -(e*F*(z_plus*dcat + z_minus*dan))
        ff(IP2,IC)  = -(e*F**2*k*gphi2)
        dd(IP2,IP2) = -(e*F**2*k*cface)
    end subroutine face_coeffs

    subroutine assemble(dt)
        real(dp), intent(in) :: dt
        real(dp) :: dW(NV,NV), dE(NV,NV), fW(NV,NV), fE(NV,NV), rj(NV,NV), gg(NV)
        real(dp) :: cW(NV), cE(NV), gW(NV), gE(NV), i, di(NV)
        integer :: j, k

        A = 0.0_dp; B = 0.0_dp; Dm = 0.0_dp; G = 0.0_dp
        do j = 1, nj
            dW = 0.0_dp; dE = 0.0_dp; fW = 0.0_dp; fE = 0.0_dp; rj = 0.0_dp; gg = 0.0_dp
            cW = 0.0_dp; cE = 0.0_dp; gW = 0.0_dp; gE = 0.0_dp
            if (j > 1) then
                cW = aW(j)*c(:,j) + (1.0_dp - aW(j))*c(:,j-1)
                gW = bW(j)*(c(:,j) - c(:,j-1))
            end if
            if (j < nj) then
                cE = aE(j)*c(:,j+1) + (1.0_dp - aE(j))*c(:,j)
                gE = bE(j)*(c(:,j+1) - c(:,j))
            end if
            call rate_derivs(c(IC,j), c(ICS,j), c(IP1,j), c(IP2,j), i, di)

            if (j == 1) then
                ! ---- Li-foil face ----
                dE(IC,IC)  = -(eps_sep_face*dcat_s)
                fE(IC,IC)  = -(eps_sep_face*z_plus*ucat_s*F*gE(IP2))
                dE(IC,IP2) = -(eps_sep_face*z_plus*ucat_s*F*cE(IC))
                gg(IC) = -i_app/F + (dE(IC,IC)*gE(IC) + fE(IC,IC)*cE(IC))
                rj(ICS,ICS) = 0.0_dp - 1.0_dp*vf_AM/dt
                dE(IP1,IP1) = -(1.0_dp - eps_sep_face)*sigma
                gg(IP1) = phi1_sign*dE(IP1,IP1)*gE(IP1)
                rj(IP2,IP2) = 1.0_dp
                gg(IP2) = 0.0_dp - c(IP2,j)

            else if (j < s) then
                ! ---- separator interior ----
                call face_coeffs(eps_sep, dcat_s, ucat_s, dan_s, uan_s, cW(IC), gW(IP2), dW, fW)
                call face_coeffs(eps_sep, dcat_s, ucat_s, dan_s, uan_s, cE(IC), gE(IP2), dE, fE)
                rj(IC,IC) = -(eps_sep/dt*dx(j))
                gg(IC) = 0.0_dp - (fW(IC,IC)*cW(IC) + dW(IC,IC)*gW(IC)) + (fE(IC,IC)*cE(IC) + dE(IC,IC)*gE(IC))
                rj(ICS,ICS) = -(1.0_dp*(1.0_dp - eps_sep)/dt)
                dW(IP1,IP1) = -(1.0_dp - eps_sep)*sigma
                dE(IP1,IP1) = -(1.0_dp - eps_sep)*sigma
                gg(IP1) = 0.0_dp - (fW(IP1,IP1)*cW(IP1) + dW(IP1,IP1)*gW(IP1)) &
                                 + (fE(IP1,IP1)*cE(IP1) + dE(IP1,IP1)*gE(IP1))
                gg(IP2) = 0.0_dp - current(fW, dW, cW, gW) + current(fE, dE, cE, gE)

            else if (j == s) then
                ! ---- separator/cathode interface ----
                call face_coeffs(eps_sep_face, dcat_s, ucat_s, dan_s, uan_s, cW(IC), gW(IP2), dW, fW)
                call face_coeffs(eps, dcat_c, ucat_c, dan_c, uan_c, cE(IC), gE(IP2), dE, fE)
                gg(IC) = 0.0_dp - (fW(IC,IC)*cW(IC) + dW(IC,IC)*gW(IC)) + (fE(IC,IC)*cE(IC) + dE(IC,IC)*gE(IC))
                dW(IP1,IP1) = -(1.0_dp - eps_sep_face)*sigma
                dE(IP1,IP1) = -(1.0_dp - eps)*sigma
                gg(IP1) = 0.0_dp - (fW(IP1,IP1)*cW(IP1) + dW(IP1,IP1)*gW(IP1)) &
                                 + (fE(IP1,IP1)*cE(IP1) + dE(IP1,IP1)*gE(IP1))
                gg(IP2) = 0.0_dp - current(fW, dW, cW, gW) + current(fE, dE, cE, gE)
                call solid_row(i, di, dt, rj, gg)

            else if (j < nj) then
                ! ---- cathode interior ----
                call face_coeffs(eps, dcat_c, ucat_c, dan_c, uan_c, cW(IC), gW(IP2), dW, fW)
                call face_coeffs(eps, dcat_c, ucat_c, dan_c, uan_c, cE(IC), gE(IP2), dE, fE)
                do k = 1, NV
                    rj(IC,k) = (spec_a*di(k)/F)*dx(j)
                    rj(IP1,k) = -((spec_a*di(k))*dx(j))
                    rj(IP2,k) = (spec_a*di(k))*dx(j)
                end do
                rj(IC,IC) = (spec_a*di(IC)/F)*dx(j) - (eps/dt)*dx(j)
                gg(IC) = -((spec_a*i/F)*dx(j)) - (fW(IC,IC)*cW(IC) + dW(IC,IC)*gW(IC)) &
                                               + (fE(IC,IC)*cE(IC) + dE(IC,IC)*gE(IC))
                dW(IP1,IP1) = -(1.0_dp - eps)*sigma
                dE(IP1,IP1) = -(1.0_dp - eps)*sigma
                gg(IP1) = (spec_a*i)*dx(j) - (fW(IP1,IP1)*cW(IP1) + dW(IP1,IP1)*gW(IP1)) &
                                           + (fE(IP1,IP1)*cE(IP1) + dE(IP1,IP1)*gE(IP1))
                gg(IP2) = -((spec_a*i)*dx(j)) - current(fW, dW, cW, gW) + current(fE, dE, cE, gE)
                call solid_row(i, di, dt, rj, gg)

            else
                ! ---- current collector ----
                call face_coeffs(eps, dcat_c, ucat_c, dan_c, uan_c, cW(IC), gW(IP2), dW, fW)
                gg(IC) = 0.0_dp - dW(IC,IC)*gW(IC) - fW(IC,IC)*cW(IC)
                dW(IP1,IP1) = -(1.0_dp - eps)*sigma
                gg(IP1) = i_app - dW(IP1,IP1)*gW(IP1)
                gg(IP2) = 0.0_dp - dW(IP2,IC)*gW(IC) - fW(IP2,IC)*cW(IC)
                call solid_row(i, di, dt, rj, gg)
            end if

            ! control-volume blocks: A dc(j-1) + B dc(j) + D dc(j+1) = G
            if (j == 1) then
                B(:,:,j) = rj - (1.0_dp - aE(j))*fE + bE(j)*dE
                Dm(:,:,j) = -(aE(j)*fE) - bE(j)*dE
            else if (j == nj) then
                A(:,:,j) = (1.0_dp - aW(j))*fW - bW(j)*dW
                B(:,:,j) = rj + bW(j)*dW + aW(j)*fW
            else
                A(:,:,j) = (1.0_dp - aW(j))*fW - bW(j)*dW
                B(:,:,j) = rj + bW(j)*dW + aW(j)*fW - (1.0_dp - aE(j))*fE + bE(j)*dE
                Dm(:,:,j) = -(aE(j)*fE) - bE(j)*dE
            end if
            G(:,j) = gg
        end do
    end subroutine assemble

    real(dp) function current(ff, dd, cf, gf)
        !! Ionic-current face value used in the residual (D-11: faithful mode omits diffusion).
        real(dp), intent(in) :: ff(NV,NV), dd(NV,NV), cf(NV), gf(NV)
        current = ff(IP2,IP2)*cf(IP2) + dd(IP2,IP2)*gf(IP2)
        if (full_current) current = current + dd(IP2,IC)*gf(IC)
    end function current

    subroutine solid_row(i, di, dt, rj, gg)
        !! vf_AM dcs/dt = -a i_n / F  (uniform particles)
        real(dp), intent(in) :: i, di(NV), dt
        real(dp), intent(inout) :: rj(NV,NV), gg(NV)
        integer :: k
        do k = 1, NV
            rj(ICS,k) = -(spec_a*di(k)/F)
        end do
        rj(ICS,ICS) = -(spec_a*di(ICS)/F) - 1.0_dp*vf_AM/dt
        gg(ICS) = +(spec_a*i/F)
    end subroutine solid_row

    ! =============================== output ===============================
    real(dp) function li_eta()
        !! Signed overpotential of the lithium counter electrode (negative on discharge).
        real(dp) :: i0_li, alpha
        i0_li = F*k_Li*(c_foil()**0.5_dp)*(c_Li_ref**0.5_dp)
        alpha = 0.5_dp
        if (.not. faithful) then           ! symmetric Butler-Volmer (D-12); i_app is the present current
            li_eta = -(R*T/(alpha*F))*asinh(i_app/(2.0_dp*i0_li))
        else if (state == 'C') then
            li_eta = 0.5_dp*log(i_app/i0_li)/(alpha*F/(R*T))
        else if (state == 'D') then
            li_eta = -(0.5_dp*log(i_app/i0_li))/(alpha*F/(R*T))
        else
            li_eta = 0.0_dp
        end if
    end function li_eta

    real(dp) function li_nernst()
        !! Corrected mode: Nernst potential of the lithium foil, (RT/F) ln(c/c_Li_ref) [V].
        li_nernst = R*T/F*log(c_foil()/c_Li_ref)
    end function li_nernst

    real(dp) function cell_voltage()
        !! Cell voltage against the lithium foil (0 V). The solver fixes the gauge with phi2 = 0 at the
        !! foil face; the equations depend only on potential differences, so the foil-referenced
        !! potentials are the solved ones minus U_Li + eta_Li (the foil metal on the solver's scale).
        !! (Imposing the foil reference as the boundary condition makes the node-1 block singular at rest.)
        if (faithful) then
            cell_voltage = c(IP1,nj) + li_eta()
        else
            cell_voltage = c(IP1,nj) + li_eta() - li_nernst()
        end if
    end function cell_voltage

    subroutine write_row_c(header, step)
        !! Corrected-mode output row: the original columns plus the current and the step index; with the crystal
        !! model also the surface and volume-mean theta of the crystals next to the separator and the collector.
        logical, intent(in) :: header
        integer, intent(in) :: step
        real(dp) :: i0_li, eta, th(4), vals(13)
        character(len=1) :: st
        if (tabulated) call track_c()
        if (use_columns) then
            st = 'R'
            if (i_app > 0) st = 'D'
            if (i_app < 0) st = 'C'
            i0_li = F*k_Li*(c_foil()**0.5_dp)*(c_Li_ref**0.5_dp)
            eta = li_eta()
            th = 0.0_dp
            if (crystal .or. agglom) th = crystal_thetas()
            vals = [time/3600.0_dp, cell_voltage(), mAhg*M*3.6_dp/F, eta*1.0e3_dp, i0_li*1.0e3_dp, c_foil(), &
                    i_app*1.0e3_dp, real(step, dp), li_nernst()*1.0e3_dp, th]
            call write_columns(header, vals, st, step)
            call profile_hook()
            return
        end if
        if (header .and. (crystal .or. agglom)) then
            write(ounit,'(A5,1X,2(A12,1X),20(A15,1X))') 'State', 'Time', 'Voltage', 'Equivalence', 'Anode_Eta', &
                'anode_exchange_c', 'Edge_c0', 'Current', 'Step', 'Li_Nernst', 'Th_surf_sep', 'Th_mean_sep', &
                'Th_surf_col', 'Th_mean_col'
            write(ounit,'(A5,1X,2(A12,1X),20(A15,1X))') 'CDR', 'hours', 'Volts', 'electron_equivs', 'mV', &
                'mA/cm2', 'mol/cm3', 'mA/cm2', '#', 'mV', '-', '-', '-', '-'
        else if (header) then
            write(ounit,'(A5,1X,2(A12,1X),20(A15,1X))') 'State', 'Time', 'Voltage', 'Equivalence', 'Anode_Eta', &
                'anode_exchange_c', 'Edge_c0', 'Current', 'Step', 'Li_Nernst'
            write(ounit,'(A5,1X,2(A12,1X),20(A15,1X))') 'CDR', 'hours', 'Volts', 'electron_equivs', 'mV', &
                'mA/cm2', 'mol/cm3', 'mA/cm2', '#', 'mV'
        end if
        st = 'R'
        if (i_app > 0) st = 'D'
        if (i_app < 0) st = 'C'
        i0_li = F*k_Li*(c_foil()**0.5_dp)*(c_Li_ref**0.5_dp)
        eta = li_eta()
        if (crystal .or. agglom) then
            th = crystal_thetas()
            write(ounit,'(A5,1X,2(F12.5,1X),5(ES15.5,1X),I15,1X,5(ES15.5,1X))') st, time/3600.0_dp, cell_voltage(), &
                mAhg*M*3.6_dp/F, eta*1.0e3_dp, i0_li*1.0e3_dp, c_foil(), i_app*1.0e3_dp, step, li_nernst()*1.0e3_dp, th
        else
            write(ounit,'(A5,1X,2(F12.5,1X),5(ES15.5,1X),I15,1X,ES15.5)') st, time/3600.0_dp, cell_voltage(), &
                mAhg*M*3.6_dp/F, eta*1.0e3_dp, i0_li*1.0e3_dp, c_foil(), i_app*1.0e3_dp, step, li_nernst()*1.0e3_dp
        end if
        call profile_hook()
    end subroutine write_row_c

    function crystal_thetas() result(th)
        !! Surface and volume-mean theta of the first (separator side) and last (collector side) crystal; in the
        !! agglomerate model, of the first and last agglomerate (surface crystals, and the mean over its volume).
        real(dp) :: th(4), vtot, ms, mc
        integer :: j
        vtot = 0.0_dp; ms = 0.0_dp; mc = 0.0_dp
        if (agglom) then
            cag = reshape(xc, [NV, nja, nl])
            do j = 1, nja
                vtot = vtot + ag_dV(j)
                ms = ms + ag_dV(j)*sigm(cag(ICS,j,1))
                mc = mc + ag_dV(j)*sigm(cag(ICS,j,nl))
            end do
            th = [sigm(cag(ICS,nja,1)), ms/vtot, sigm(cag(ICS,nja,nl)), mc/vtot]
            return
        end if
        do j = 1, nj_crystal
            vtot = vtot + xtal_V(j)
            ms = ms + xtal_V(j)*sigm(xc(j,1))
            mc = mc + xtal_V(j)*sigm(xc(j,nl))
        end do
        th = [sigm(xc(nj_crystal,1)), ms/vtot, sigm(xc(nj_crystal,nl)), mc/vtot]
    end function crystal_thetas

    subroutine write_row(header)
        logical, intent(in) :: header
        real(dp) :: equiv, i0_li, eta
        if (header) then
            write(ounit,'(A5,1X,2(A12,1X),20(A15,1X))') 'State', 'Time', 'Voltage', 'Equivalence', 'Anode_Eta', &
                'anode_exchange_c', 'Edge_c0'
            write(ounit,'(A5,1X,2(A12,1X),20(A15,1X))') 'CDR', 'hours', 'Volts', 'electron_equivs', 'mV', &
                'mA/cm2', 'mol/cm3'
        end if
        equiv = mAhg*M*lit36/F
        i0_li = F*k_Li*(c_foil()**0.5_dp)*(c_Li_ref**0.5_dp)
        eta = li_eta()
        write(ounit,'(A5,1X,2(F12.5,1X),20(ES15.5,1X))') state, time/real(3600, dp), c(IP1,nj) + eta, equiv, &
            eta*1.0e3_dp, i0_li*1.0e3_dp, c(IC,1)
    end subroutine write_row

end program lfp
