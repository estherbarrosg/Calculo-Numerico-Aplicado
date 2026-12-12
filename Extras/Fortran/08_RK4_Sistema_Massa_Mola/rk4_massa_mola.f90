! =============================================================================
! rk4_massa_mola.f90 - Runge-Kutta de 4a ordem para um SISTEMA de EDOs:
!                      oscilador massa-mola-amortecedor
!
! Uma massa m presa a uma mola (rigidez k) e a um amortecedor (coeficiente c)
! e solta do repouso com deslocamento x0:
!
!     m x'' + c x' + k x = 0,     x(0) = x0,   x'(0) = 0.
!
! A EDO de 2a ordem vira um sistema de duas EDOs de 1a ordem, com
! y(1) = x (posicao) e y(2) = v (velocidade):
!
!     y(1)' = y(2)
!     y(2)' = -(c y(2) + k y(1))/m
!
! O RK4 e aplicado ao VETOR y: cada inclinacao k1...k4 tem duas componentes.
! Com c^2 < 4mk (subamortecido) a solucao exata e
!     x(t) = x0 e^(-zeta wn t) [cos(wd t) + (zeta wn/wd) sin(wd t)],
!     wn = sqrt(k/m), zeta = c/(2 sqrt(k m)), wd = wn sqrt(1 - zeta^2).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall rk4_massa_mola.f90 -o rk4_massa_mola
!     ./rk4_massa_mola                 (Windows: .\rk4_massa_mola.exe)
! Saidas: outputs/resultados.txt e outputs/trajetoria.dat
! =============================================================================
program rk4_massa_mola
    implicit none
    ! ---------------- dados do problema ----------------
    integer, parameter :: n_equacoes = 2           ! x e v
    real*8, parameter :: massa = 1.0d0             ! m [kg]
    real*8, parameter :: amortecimento = 0.4d0     ! c [N s/m]
    real*8, parameter :: rigidez = 4.0d0           ! k [N/m]
    real*8, parameter :: x_inicial = 0.05d0        ! x0 [m]
    real*8, parameter :: tempo_final = 10.0d0      ! [s]
    real*8, parameter :: passo_base = 0.1d0        ! passo da trajetoria gravada [s]
    integer, parameter :: n_passos_teste = 4       ! passos do estudo de convergencia
    ! ---------------- variaveis ----------------
    real*8 :: estado(n_equacoes)                   ! y = (x [m], v [m/s])
    real*8 :: passo, tempo                         ! h [s] e t [s]
    real*8 :: x_final                              ! x(10 s) da trajetoria gravada [m]
    real*8 :: omega_n, zeta, omega_d               ! [rad/s], [-], [rad/s]
    real*8 :: energia_inicial, energia             ! energia mecanica [J]
    real*8 :: erro(n_passos_teste)                 ! |x_RK4 - x_exato| em t final [m]
    integer :: n_passos, i, j

    ! ---- parametros da solucao exata ----
    omega_n = sqrt(rigidez/massa)
    zeta = amortecimento/(2.0d0*sqrt(rigidez*massa))
    omega_d = omega_n*sqrt(1.0d0 - zeta**2)

    open(30, file='outputs/resultados.txt', status='replace')
    write(30,'(a)') 'Oscilador massa-mola-amortecedor por RK4 (sistema de 2 EDOs)'
    write(30,'(a,f8.4,a,f8.4,a,f8.4,a)') 'wn = ', omega_n, ' rad/s   zeta = ', zeta, &
        '   wd = ', omega_d, ' rad/s'
    write(30,'(a,f8.4,a)') 'periodo amortecido Td = 2 pi/wd = ', 8.0d0*atan(1.0d0)/omega_d, ' s'

    ! ---- 1) trajetoria com o passo base, gravada para os graficos ----
    passo = passo_base
    n_passos = nint(tempo_final/passo)             ! arredonda: tf/h pode dar 99,9999...
    estado(1) = x_inicial                          ! condicao inicial: FORA do laco
    estado(2) = 0.0d0
    energia_inicial = energia_mecanica(estado)
    open(20, file='outputs/trajetoria.dat', status='replace')
    write(20,'(a)') '# t [s]   x RK4 [m]   v RK4 [m/s]   x exato [m]   energia [J]'
    write(20,'(5es16.8)') 0.0d0, estado(1), estado(2), x_exato(0.0d0), energia_inicial
    ! avanca a simulacao passo a passo ate o tempo final
    do i = 1, n_passos
        call passo_rk4(estado, passo)
        tempo = i*passo                            ! instante no fim do passo (sem acumular)
        write(20,'(5es16.8)') tempo, estado(1), estado(2), x_exato(tempo), energia_mecanica(estado)
    end do
    close(20)
    energia = energia_mecanica(estado)
    x_final = estado(1)
    write(30,'(a)') ''
    write(30,'(a,f5.2,a)') 'Trajetoria com h = ', passo_base, ' s (outputs/trajetoria.dat):'
    write(30,'(a,f14.10,a)') '  x(10 s) RK4   = ', estado(1), ' m'
    write(30,'(a,f14.10,a)') '  x(10 s) exato = ', x_exato(tempo_final), ' m'
    write(30,'(a,es12.4,a)') '  energia inicial = ', energia_inicial, ' J'
    write(30,'(a,es12.4,a,f6.2,a)') '  energia final   = ', energia, ' J (', &
        100.0d0*energia/energia_inicial, ' % da inicial)'

    ! ---- 2) estudo de convergencia: h = 0,4; 0,2; 0,1; 0,05 s ----
    write(30,'(a)') ''
    write(30,'(a)') '    h [s]   passos   erro em x(10 s) [m]   ordem observada'
    ! repete a simulacao inteira com h cada vez menor
    do j = 1, n_passos_teste
        passo = 0.4d0/2.0d0**(j - 1)
        n_passos = nint(tempo_final/passo)
        estado(1) = x_inicial
        estado(2) = 0.0d0
        ! integra de 0 ate o tempo final com o passo atual
        do i = 1, n_passos
            call passo_rk4(estado, passo)
        end do
        erro(j) = abs(estado(1) - x_exato(tempo_final))
        ! o primeiro passo nao tem anterior para calcular a ordem
        if (j == 1) then
            write(30,'(f9.4,i9,es20.4)') passo, n_passos, erro(j)
        else
            ! ordem p: erro ~ C h^p  ->  p = log2(erro(h)/erro(h/2))
            write(30,'(f9.4,i9,es20.4,f16.3)') passo, n_passos, erro(j), &
                log(erro(j-1)/erro(j))/log(2.0d0)
        end if
    end do
    close(30)
    write(*,'(a,f14.10,a,f14.10)') 'x(10 s): RK4 = ', x_final, '   exato = ', x_exato(tempo_final)
    write(*,*) 'Resultados em outputs/resultados.txt'

contains

    ! modelo fisico: derivadas dy/dt = F(y). E o UNICO trecho que muda de
    ! problema para problema; o passo do RK4 abaixo serve para qualquer sistema.
    ! (Este sistema nao depende explicitamente de t; se dependesse, t entraria
    ! como argumento aqui e no passo do RK4, avaliado em t, t + h/2 e t + h.)
    subroutine derivadas(y, dy)
        real*8, intent(in) :: y(n_equacoes)
        real*8, intent(out) :: dy(n_equacoes)
        dy(1) = y(2)                                          ! x' = v
        dy(2) = -(amortecimento*y(2) + rigidez*y(1))/massa    ! v' = -(c v + k x)/m
    end subroutine derivadas

    ! um passo do RK4 para o vetor y: avanca y de t para t + h
    subroutine passo_rk4(y, h)
        real*8, intent(in) :: h
        real*8, intent(inout) :: y(n_equacoes)
        real*8 :: k1(n_equacoes), k2(n_equacoes), k3(n_equacoes), k4(n_equacoes)
        real*8 :: y_provisorio(n_equacoes)          ! ponto onde cada inclinacao e medida
        integer :: i
        call derivadas(y, k1)                        ! inclinacao no inicio
        ! estado provisorio para k2: meio passo com a inclinacao k1
        do i = 1, n_equacoes
            y_provisorio(i) = y(i) + h/2.0d0*k1(i)
        end do
        call derivadas(y_provisorio, k2)             ! no meio, usando k1
        ! estado provisorio para k3: meio passo com a inclinacao k2
        do i = 1, n_equacoes
            y_provisorio(i) = y(i) + h/2.0d0*k2(i)
        end do
        call derivadas(y_provisorio, k3)             ! no meio, usando k2
        ! estado provisorio para k4: passo inteiro com a inclinacao k3
        do i = 1, n_equacoes
            y_provisorio(i) = y(i) + h*k3(i)
        end do
        call derivadas(y_provisorio, k4)             ! no fim, usando k3
        do i = 1, n_equacoes                            ! media ponderada 1-2-2-1
            y(i) = y(i) + h/6.0d0*(k1(i) + 2.0d0*k2(i) + 2.0d0*k3(i) + k4(i))
        end do
    end subroutine passo_rk4

    ! solucao exata (caso subamortecido) [m]
    real*8 function x_exato(t)
        real*8, intent(in) :: t
        x_exato = x_inicial*exp(-zeta*omega_n*t) &
                * (cos(omega_d*t) + zeta*omega_n/omega_d*sin(omega_d*t))
    end function x_exato

    ! energia mecanica E = m v^2/2 + k x^2/2 [J]
    real*8 function energia_mecanica(y)
        real*8, intent(in) :: y(n_equacoes)
        energia_mecanica = 0.5d0*massa*y(2)**2 + 0.5d0*rigidez*y(1)**2
    end function energia_mecanica

end program rk4_massa_mola
