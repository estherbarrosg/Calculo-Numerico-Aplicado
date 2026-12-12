! =============================================================================
! regressao.f90 - Regressao por minimos quadrados (reta e exponencial linearizada)
!
! Caso A: ensaio de perda de calor de um transformador, Q = a0 + a1*dT.
!         A inclinacao a1 e o produto hA [W/K].
! Caso B: resfriamento medido de um motor, T(t) = Tinf + theta0*exp(-k t).
!         Linearizado: ln(T - Tinf) = ln(theta0) - k t (reta em t).
! Os dois casos usam a MESMA rotina regressao_linear (sem repetir logica).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall regressao.f90 -o regressao
!     ./regressao                  (Windows: .\regressao.exe)
! Entradas: inputs/ensaio.dat e inputs/medicoes.dat
! Saidas:   outputs/resultados.txt, outputs/ajuste_linear.dat,
!           outputs/ajuste_exponencial.dat
! =============================================================================
program regressao
    implicit none
    integer, parameter :: na = 8      ! pontos do ensaio (caso A)
    integer, parameter :: nb = 11     ! pontos das medicoes (caso B)
    real*8, parameter :: tinf = 25.0d0  ! ambiente do caso B [C]
    real*8 :: dtm(na), qm(na)          ! caso A: dT [K] e Q [W]
    real*8 :: tm(nb), temp(nb), z(nb)  ! caso B: t [min], T [C], z = ln(T - Tinf)
    real*8 :: a0, a1, r2, ha, k, theta0, x
    integer :: i

    open(30, file='outputs/resultados.txt', status='replace')
    write(30,'(a)') 'Regressao por minimos quadrados em Fortran'

    ! ===== Caso A: reta Q = a0 + a1*dT =====
    open(10, file='inputs/ensaio.dat', status='old')
    ! le os na pares (dT, Q) do ensaio
    do i = 1, na
        read(10,*) dtm(i), qm(i)
    end do
    close(10)
    call regressao_linear(na, dtm, qm, a0, a1, r2)
    ha = a1                             ! guarda hA: a0 e a1 serao reusados no caso B
    write(30,'(a)') ''
    write(30,'(a)') 'Caso A - ensaio do transformador: Q = a0 + a1*dT'
    write(30,'(a,f10.4,a)') '  a0 = ', a0, ' W'
    write(30,'(a,f10.4,a)') '  a1 = hA = ', a1, ' W/K'
    write(30,'(a,f10.6)')   '  r2 = ', r2
    write(30,'(a)') '      dT [K]      Q medido [W]   Q ajustado [W]   residuo [W]'
    ! tabela: medido, ajustado e residuo de cada ponto
    do i = 1, na
        write(30,'(f12.1,3f17.2)') dtm(i), qm(i), a0 + a1*dtm(i), qm(i) - a0 - a1*dtm(i)
    end do
    open(20, file='outputs/ajuste_linear.dat', status='replace')
    ! 101 pontos da reta ajustada para o grafico
    do i = 0, 100
        x = 0.9d0*i                     ! dT de 0 a 90 K
        write(20,*) x, a0 + a1*x
    end do
    close(20)

    ! ===== Caso B: exponencial linearizada =====
    open(10, file='inputs/medicoes.dat', status='old')
    ! le os nb pares (t, T) do resfriamento do motor
    do i = 1, nb
        read(10,*) tm(i), temp(i)
    end do
    close(10)
    ! linearizacao: z = ln(T - Tinf) e uma reta em t
    do i = 1, nb
        z(i) = log(temp(i) - tinf)      ! log = logaritmo natural
    end do
    call regressao_linear(nb, tm, z, a0, a1, r2)
    k = -a1
    theta0 = exp(a0)
    write(30,'(a)') ''
    write(30,'(a)') 'Caso B - resfriamento do motor: ln(T - Tinf) = ln(theta0) - k t'
    write(30,'(a,f10.6,a)') '  k = ', k, ' 1/min'
    write(30,'(a,f10.4,a)') '  theta0 = ', theta0, ' C'
    write(30,'(a,f10.6,a)') '  r2 (em ln) = ', r2, ''
    write(30,'(a,f10.4,a)') '  tempo para T = 40 C pelo modelo: ', log(theta0/(40.0d0 - tinf))/k, ' min'
    write(30,'(a)') '     t [min]      T medido [C]   T ajustado [C]'
    ! tabela: medido e ajustado em cada instante
    do i = 1, nb
        write(30,'(f12.1,2f17.2)') tm(i), temp(i), tinf + theta0*exp(-k*tm(i))
    end do
    open(20, file='outputs/ajuste_exponencial.dat', status='replace')
    ! 101 pontos da curva ajustada para o grafico
    do i = 0, 100
        x = 0.6d0*i                     ! t de 0 a 60 min
        write(20,*) x, tinf + theta0*exp(-k*x)
    end do
    close(20)
    close(30)

    write(*,'(a,f10.4,a)') 'Caso A: hA = ', ha, ' W/K'
    write(*,'(a,f10.6,a)') 'Caso B: k  = ', k, ' 1/min'
    write(*,'(a)') 'Relatorio completo em outputs/resultados.txt'

contains
    ! Reta de minimos quadrados y = a0 + a1*x e coeficiente de determinacao r2.
    ! Generica: serve para qualquer par de vetores (x, y) com n pontos.
    subroutine regressao_linear(np, x, y, a0, a1, r2)
        integer, intent(in) :: np
        real*8, intent(in)  :: x(np), y(np)
        real*8, intent(out) :: a0, a1, r2
        real*8 :: sx, sy, sxx, sxy, ym, st, sr
        integer :: i
        sx = 0.0d0                      ! acumuladores zerados FORA do laco
        sy = 0.0d0
        sxx = 0.0d0
        sxy = 0.0d0
        do i = 1, np                     ! DENTRO: uma parcela por ponto
            sx  = sx  + x(i)
            sy  = sy  + y(i)
            sxx = sxx + x(i)**2
            sxy = sxy + x(i)*y(i)
        end do
        a1 = (np*sxy - sx*sy)/(np*sxx - sx**2)   ! DEPOIS: usa as somas completas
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
end program regressao
