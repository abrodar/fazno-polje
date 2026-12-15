program model_a
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    ! deklaracija spremenljivk
    real(dp), allocatable :: F_PREV(:, :) ! zacetno fazno polje
    real(dp), allocatable :: F(:, :) ! fazno polje
    real(dp) :: L ! dolzina
    !real(dp) :: H ! visina; L = H
    real(dp) :: N ! število točk brez navideznih
    real(dp) :: dx ! korak v x-smer mreže
    real(dp) :: dy ! korak v y-smer mreže
    real(dp) :: h ! h = dx = dy = L / N, H = L 
    real(dp) :: t_end ! čas izvajanja 
    real(dp) :: dt ! časovni korak
    real(dp) :: c1, c2 ! konstante za lazji izracun
    integer :: nt ! maksimalno število časovnih korakov 
    integer :: nx ! stevilo tock v x smer
    integer :: ny ! stevilo tock v y smer
    integer :: i, j, k, m
    integer :: nseed ! velikost tabele semena
    integer :: g
    integer, allocatable :: seed(:) ! seme generatorja nakljucnih stevil
    integer :: t_snap(8) 
    integer :: n_t_snap(8)
    integer :: u
    character(len=64) :: filename
    ! inicializacija spremenljivk
    L = 80
    nx = 402
    ny = 402
    g = (nx - 2) / 100
    N = nx - 2
    h = L / N
    dx = L / N
    dy = L / N ! L = H
    allocate(F(1:ny, 1:nx))
    allocate(F_PREV(1:ny, 1:nx))
    t_end = 500
    dt = 0.8_dp * ((h ** 2) / 4)
    nt = CEILING(t_end / dt)
    dt = t_end / nt ! popravek casovnega koraka
    c1 = dt / dx ** 2
    c2 = dt / dy ** 2
    t_snap = [1, 5, 10, 20, 50, 100, 250, 500]
    do i = 1, 8 
        n_t_snap(i) = nint(t_snap(i) / dt)
    end do 
    ! fiksiramo seme generatorja naključnih števil
    call random_seed(size=nseed) ! pridobi velikost tabele semena
    allocate(seed(nseed)) ! alociraj tabelo velikosti nseed
    seed = 12345 ! nastavi vsa polja nove tabele na 12345
    call random_seed(put=seed) ! v vsakem zagonu programa uporabimo isto seme
   
    do i = 2, nx - 1, g
        do j = 2, ny - 1, g
            call random_stdnormal(F_PREV(j, i))
            F_PREV(j, i) = 0.001_dp * F_PREV(j, i)
            do k = 0, g - 1 
                do m = 0, g - 1
                    F_PREV(j + k, i + m) = F_PREV(j, i)
                end do 
            end do 
        end do 
    end do 
    ! periodicni robni pogoji
    do i = 2, nx - 1 
        F_PREV(1, i) = F_PREV(ny - 1, i)
        F_PREV(ny, i) = F_PREV(2, i) 
    end do 
    do j = 2, ny - 1
        F_PREV(j, 1) = F_PREV(j, nx - 1)
        F_PREV(j, nx) = F_PREV(j, 2)
    end do
    
    open(newunit=u, file='start.data', status='replace', action='write')
    do j = 2, ny - 1
        write(u, '(*(ES14.6, 1X))') F_PREV(j, 2:nx-1) 
    end do 
    close(u)

    do k = 1, nt
        do i = 2, nx - 1
            do j = 2, ny - 1
                F(j, i) = c1 * (F_PREV(j, i + 1) - 2 * F_PREV(j, i) + F_PREV(j, i - 1)) + &
                          c2 * (F_PREV(j + 1, i) - 2 * F_PREV(j, i) + F_PREV(j - 1, i)) + &
                          dt * F_PREV(j, i) - &
                          dt * F_PREV(j, i) ** 3 + &
                          F_PREV(j, i)    
            end do
        end do
        ! periodicni robni pogoji
        do i = 2, nx - 1 
            F(1, i) = F(ny - 1, i)
            F(ny, i) = F(2, i) 
        end do 
        do j = 2, ny - 1
            F(j, 1) = F(j, nx - 1)
            F(j, nx) = F(j, 2)
        end do
        F_PREV = F
        ! snapshot
        if (any(n_t_snap == k)) then 
            write(filename, '(A, I0, A)') 'snap_a_', findloc(n_t_snap, k, 1), '.data'
            open(newunit=u, file=filename, status='replace', action='write')
            do j = 2, ny - 1
                write(u, '(*(ES14.6, 1X))') F(j, 2:nx-1)
            end do 
            close(u)
        end if
    end do

    deallocate(F, F_PREV, seed)

    contains 
        subroutine random_stduniform(u)
            implicit none
            real(dp),intent(out) :: u
            real(dp) :: r
            call random_number(r)
            u = 1 - r
        end subroutine random_stduniform

        subroutine random_stdnormal(x)
            implicit none
            real(dp),intent(out) :: x
            real(dp),parameter :: pi = acos(-1.0_dp)
            real(dp) :: u1,u2
            call random_stduniform(u1)
            call random_stduniform(u2)
            x = sqrt(-2*log(u1))*cos(2*pi*u2)
        end subroutine random_stdnormal
end program
