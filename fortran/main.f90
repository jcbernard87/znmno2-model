!> Zn/MnO2 cell model: usage  znmno2_f [input.nml]   (default input file: znmno2.nml)
!>
!> &run mode = 'corrected' (default), 'faithful_charge' or 'faithful_phcell'; data_dir = folder of the spline tables.
!> The output file is set in &output. See docs/model.md and docs/parameters.md.
!>
!> SPDX-License-Identifier: BSD-3-Clause
program znmno2
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use zn_faithful, only: run_faithful
    use zn_corrected, only: run_corrected
    use zn_params, only: stop_with_error
    implicit none
    character(len=32) :: mode = 'corrected'
    character(len=512) :: data_dir = 'python/znmno2_model/data'
    character(len=512) :: file = 'znmno2_out.txt'
    real(8) :: write_interval = 60.0d0
    character(len=512) :: restart_read = '', restart_write = ''   ! read again by the corrected model (params.f90)
    character(len=1024) :: columns = '', profile_vars = '', profile_times = ''   ! these too
    character(len=512) :: profile_file = ''
    integer :: profile_every = 0
    character(len=512) :: input_file
    character(len=128) :: reason
    character(len=512) :: out_file
    integer :: u, ios, nsteps
    real(8) :: mAhg
    namelist /run/ mode, data_dir
    namelist /output/ file, write_interval, restart_read, restart_write, columns, profile_file, profile_vars, &
        profile_every, profile_times

    input_file = 'znmno2.nml'
    if (command_argument_count() >= 1) call get_command_argument(1, input_file)
    open(newunit=u, file=trim(input_file), status='old', action='read', iostat=ios)
    if (ios /= 0) call fail('cannot open the input file')
    call check_syntax(u)
    read(u, nml=run, iostat=ios)
    if (ios > 0) call fail('error reading &run')
    rewind(u)
    read(u, nml=output, iostat=ios)
    if (ios > 0) call fail('error reading &output')
    if (trim(mode) /= 'corrected' .and. (len_trim(restart_read) > 0 .or. len_trim(restart_write) > 0)) &
        call fail('restart files need mode=''corrected''')
    if (trim(mode) /= 'corrected' .and. (len_trim(columns) > 0 .or. len_trim(profile_file) > 0)) &
        call fail('columns and profiles need mode=''corrected''')
    select case (trim(mode))
    case ('faithful_charge', 'faithful_phcell')
        call run_faithful(mode(10:15), u, trim(data_dir), trim(file), reason)
        write(*, '(A)') trim(mode)//': '//trim(reason)//'; wrote '//trim(file)
    case ('corrected')
        call run_corrected(u, trim(data_dir), out_file, reason, nsteps, mAhg)
        write(*, '(A,I0,A,F0.1,A)') 'exit '''//trim(reason)//''' after ', nsteps, ' steps, ', mAhg, &
            ' mAh/g; wrote '//trim(out_file)
    case default
        call stop_with_error('mode must be corrected, faithful_charge or faithful_phcell')
    end select
    close(u)
contains

    subroutine check_syntax(u)
        !! The file must hold only closed groups of `name = value` entries: known groups, each once; in a group,
        !! each name once, with one finite value. NAMELIST input accepts or silently skips most other text.
        integer, intent(in) :: u
        character(len=12), parameter :: known(11) = [character(len=12) :: 'run', 'faithful', 'cell', 'solids', &
            'electrolyte', 'reactions', 'options', 'constants', 'protocol', 'numerics', 'output']
        logical :: seen(size(known)), comment
        character(len=1) :: ch, quote
        character(len=64) :: group, name                ! the open group; the last name in it
        character(len=:), allocatable :: word, last     ! the word being read; the word before it
        character(len=:), allocatable :: names          ! the group's names so far, between blanks
        integer :: ios, g, nwords                       ! nwords: since the group's start or the last '='
        real(8) :: x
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
                    if (g == 0) call fail('unknown namelist group &'//trim(group))
                    if (seen(g)) call fail('namelist group &'//trim(group)//' appears twice')
                    seen(g) = .true.
                    name = '&'//group; names = ' '; nwords = 0
                else
                    if (group == ' ') call fail('text outside a namelist group: '//word)
                    nwords = nwords + 1
                    last = word
                    x = 0
                    read(word, *, iostat=ios) x
                    if (ios == 0 .and. .not. ieee_is_finite(x)) &
                        call fail(''''//trim(name)//''' must be a finite number, got '//word)
                end if
                word = ''
            end if
            select case (ch)
            case ('!')
                comment = .true.
            case ('&')
                if (group /= ' ') call fail('namelist group &'//trim(group)//' has no closing /')
                word = '&'
            case ('''', '"')
                if (group == ' ') call fail('text outside a namelist group: '//ch)
                quote = ch
                nwords = nwords + 1
            case ('=', '/')
                if (group == ' ') call fail('text outside a namelist group: '//ch)
                ! since the last '=': its value, and before the next '=' that one's name
                if (nwords /= merge(0, 1, names == ' ') + merge(1, 0, ch == '=')) &
                    call fail('&'//trim(group)//': expected name = value after '//trim(name))
                nwords = 0
                if (ch == '/') then
                    group = ' '
                    cycle
                end if
                name = lower(last)
                if (index(names, ' '//trim(name)//' ') > 0) &
                    call fail(''''//trim(name)//''' appears twice in &'//trim(group))
                names = names//trim(name)//' '
            end select
        end do
        if (group /= ' ' .or. len(word) > 0) call fail('namelist group &'//trim(group)//' has no closing /')
        rewind(u)
    end subroutine check_syntax

    function lower(str) result(out)
        character(len=*), intent(in) :: str
        character(len=len(str)) :: out
        integer :: i
        out = str
        do i = 1, len(str)
            if (str(i:i) >= 'A' .and. str(i:i) <= 'Z') out(i:i) = achar(iachar(str(i:i)) + 32)
        end do
    end function lower

    subroutine fail(msg)
        !! Stop with the message and a non-zero exit status (as the model's own errors do).
        character(len=*), intent(in) :: msg
        write(*, '(A)') 'error: '//msg
        stop 1
    end subroutine fail

end program znmno2
