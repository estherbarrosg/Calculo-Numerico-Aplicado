! =============================================================================
! transformador.f90 - Resfriamento de um transformador desligado
!
! Junta tres metodos da disciplina num unico problema:
!   1) regressao por minimos quadrados: hA = inclinacao da reta Q x dT do ensaio;
!   2) RK4: mc dT/dt = -hA (T - Tinf), de t = 0 a 60 min, com h = 1 min;
!   3) trapezio e Simpson: energia liberada E = integral de hA (T - Tinf) dt e
!      temperatura media na primeira hora, conferidas pelo balanco mc (T0 - T).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall transformador.f90 -o transformador
!     ./transformador              (Windows: .\transformador.exe)
! Entrada: inputs/ensaio.dat (dT [K], Q [W])
! Saida:   outputs/resultados.txt e outputs/resfriamento.dat (t, T RK4, T exata)
! =============================================================================
program transformador
    implicit none
    integer, parameter :: nd = 8           ! pontos do ensaio
    integer, parameter :: n  = 60          ! passos no tempo (intervalos)
    real*8, parameter :: mc   = 45000.0d0  ! massa x calor especifico [J/K]
    real*8, parameter :: tinf = 25.0d0     ! temperatura ambiente [C]
    real*8, parameter :: t0   = 95.0d0     ! temperatura no desligamento [C]
    real*8, parameter :: h    = 1.0d0      ! passo [min]
    real*8 :: dtm(nd), qm(nd), a0, ha, r2, k
    real*8 :: tt(0:n), q(0:n), hs, etrap, esimp, ebal, tmed, tex
    integer :: i

    ! ===== 1) ensaio e regressao =====
    open(10, file='inputs/ensaio.dat', status='old')
    ! le os nd pares (dT, Q) do ensaio
    do i = 1, nd
        read(10,*) dtm(i), qm(i)
    end do
    close(10)
    call regressao_linear(nd, dtm, qm, a0, ha, r2)
    k = ha/mc*60.0d0                       ! [1/s] -> [1/min], pois h esta em min

    ! ===== 2) RK4 guardando a temperatura em todos os instantes =====
    tt(0) = t0                             ! condicao inicial: FORA do laco
    ! RK4: cada passo parte do valor anterior
    do i = 1, n
        tt(i) = passo_rk4(tt(i-1), h)      ! cada passo parte do valor anterior
    end do
    open(20, file='outputs/resfriamento.dat', status='replace')
    ! numerico e exato lado a lado, para o grafico
    do i = 0, n
        write(20,*) i*h, tt(i), tinf + (t0 - tinf)*exp(-k*i*h)
    end do
    close(20)
    tex = tinf + (t0 - tinf)*exp(-k*n*h)

    ! ===== 3) integrais: energia (Q em W, passo em s) e temperatura media =====
    do i = 0, n
        q(i) = ha*(tt(i) - tinf)           ! potencia perdida [W]
    end do
    hs = h*60.0d0                          ! passo em segundos, para E sair em J
    etrap = trapezio(n, hs, q)
    esimp = simpson(n, hs, q)
    ebal  = mc*(tt(0) - tt(n))             ! conferencia: energia que saiu do oleo
    tmed  = simpson(n, h, tt)/(n*h)        ! media = integral / duracao

    open(30, file='outputs/resultados.txt', status='replace')
    write(30,'(a)') 'Resfriamento de um transformador: regressao + RK4 + trapezio/Simpson'
    write(30,'(a)') ''
    write(30,'(a)') '1) Regressao Q = a0 + a1 dT do ensaio'
    write(30,'(a,f10.4,a)') '   a0 = ', a0, ' W'
    write(30,'(a,f10.4,a)') '   a1 = hA = ', ha, ' W/K'
    write(30,'(a,f10.6)')   '   r2 = ', r2
    write(30,'(a,f10.6,a)') '   k = 60 hA/mc = ', k, ' 1/min'
    write(30,'(a)') ''
    write(30,'(a)') '2) RK4 com h = 1 min'
    write(30,'(a,f12.6,a)') '   T(1 min)  = ', tt(1), ' C'
    write(30,'(a,f12.6,a)') '   T(60 min) = ', tt(n), ' C'
    write(30,'(a,f12.6,a)') '   exata     = ', tex, ' C'
    write(30,'(a,es12.4,a)') '   erro      = ', tt(n) - tex, ' C'
    write(30,'(a)') ''
    write(30,'(a)') '3) Energia liberada na primeira hora'
    write(30,'(a,f14.2,a)') '   trapezio = ', etrap, ' J'
    write(30,'(a,f14.2,a)') '   Simpson  = ', esimp, ' J'
    write(30,'(a,f14.2,a)') '   balanco  = ', ebal, ' J'
    write(30,'(a,f10.4,a)') '   temperatura media (Simpson) = ', tmed, ' C'
    write(30,'(a,f10.4,a)') '   media exata = ', tinf + (t0 - tinf)*(1.0d0 - exp(-k*n*h))/(k*n*h), ' C'
    close(30)

    write(*,'(a,f10.4,a)') 'hA = ', ha, ' W/K'
    write(*,'(a,f12.6,a)') 'T(60 min) = ', tt(n), ' C'
    write(*,'(a,f14.2,a)') 'E Simpson = ', esimp, ' J'
    write(*,'(a)') 'Relatorio completo em outputs/resultados.txt'

contains
    real*8 function f(temp)                ! lado direito da EDO [C/min]
        real*8, intent(in) :: temp
        f = -k*(temp - tinf)
    end function f

    real*8 function passo_rk4(y, dt)
        real*8, intent(in) :: y, dt
        real*8 :: k1, k2, k3, k4
        k1 = f(y)
        k2 = f(y + dt/2.0d0*k1)
        k3 = f(y + dt/2.0d0*k2)
        k4 = f(y + dt*k3)
        passo_rk4 = y + dt/6.0d0*(k1 + 2.0d0*k2 + 2.0d0*k3 + k4)
    end function passo_rk4

    subroutine regressao_linear(np, x, y, a0, a1, r2)
        integer, intent(in) :: np
        real*8, intent(in)  :: x(np), y(np)
        real*8, intent(out) :: a0, a1, r2
        real*8 :: sx, sy, sxx, sxy, ym, st, sr
        integer :: i
        sx = 0.0d0
        sy = 0.0d0
        sxx = 0.0d0
        sxy = 0.0d0
        ! somatorios das equacoes normais
        do i = 1, np
            sx  = sx  + x(i)
            sy  = sy  + y(i)
            sxx = sxx + x(i)**2
            sxy = sxy + x(i)*y(i)
        end do
        a1 = (np*sxy - sx*sy)/(np*sxx - sx**2)
        a0 = (sy - a1*sx)/np
        ym = sy/np
        st = 0.0d0
        sr = 0.0d0
        ! St (espalhamento em torno da media) e Sr (em torno da reta)
        do i = 1, np
            st = st + (y(i) - ym)**2
            sr = sr + (y(i) - a0 - a1*x(i))**2
        end do
        r2 = 1.0d0 - sr/st
    end subroutine regressao_linear

    real*8 function trapezio(n, dx, v)
        integer, intent(in) :: n
        real*8, intent(in)  :: dx, v(0:n)
        integer :: i
        trapezio = v(0) + v(n)
        ! pontos internos entram com peso 2
        do i = 1, n-1
            trapezio = trapezio + 2.0d0*v(i)
        end do
        trapezio = dx/2.0d0*trapezio
    end function trapezio

    real*8 function simpson(n, dx, v)
        integer, intent(in) :: n
        real*8, intent(in)  :: dx, v(0:n)
        integer :: i
        simpson = v(0) + v(n)
        ! pontos de indice impar entram com peso 4
        do i = 1, n-1, 2
            simpson = simpson + 4.0d0*v(i)
        end do
        ! pontos de indice par internos entram com peso 2
        do i = 2, n-2, 2
            simpson = simpson + 2.0d0*v(i)
        end do
        simpson = dx/3.0d0*simpson
    end function simpson
end program transformador
