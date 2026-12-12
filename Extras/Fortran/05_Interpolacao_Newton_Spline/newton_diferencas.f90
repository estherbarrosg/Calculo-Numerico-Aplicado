! =============================================================================
! newton_diferencas.f90 - Polinomio interpolador de Newton (diferencas divididas)
!
! Problema: estimar ln 2 conhecendo apenas ln x em x = 1, 4, 6 e 5.
! O polinomio de Newton de grau g passa pelos g+1 primeiros pontos:
!
!   p_g(x) = f[x1] + f[x1,x2](x - x1) + f[x1,x2,x3](x - x1)(x - x2) + ...
!
! Os coeficientes f[...] sao as diferencas divididas, calculadas numa tabela.
! A vantagem da forma de Newton: subir um grau so ACRESCENTA um termo, sem
! refazer os anteriores. O programa estima ln 2 com graus 1, 2 e 3 e compara
! com o valor exato (0,693147...).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall newton_diferencas.f90 -o newton_diferencas
!     ./newton_diferencas              (Windows: .\newton_diferencas.exe)
! Saidas: outputs/resultados_newton.txt e outputs/curvas_newton.dat
! =============================================================================
program newton_diferencas
    implicit none
    integer, parameter :: n_pontos = 4               ! pontos tabelados
    real*8, parameter :: x_estimado = 2.0d0          ! onde estimar f
    integer, parameter :: n_curva = 101              ! pontos das curvas para o grafico
    real*8 :: x_tabela(n_pontos)                     ! abscissas dos pontos
    real*8 :: diferencas(n_pontos, n_pontos)         ! tabela de diferencas divididas
    real*8 :: estimativa, valor_exato, erro_relativo ! p_g(2), ln 2 e erro [%]
    real*8 :: x_curva                                ! abscissa das curvas
    integer :: i, j, grau

    ! ---- pontos tabelados (fora de ordem de proposito: a forma de Newton aceita) ----
    x_tabela(1) = 1.0d0
    x_tabela(2) = 4.0d0
    x_tabela(3) = 6.0d0
    x_tabela(4) = 5.0d0
    ! coluna 1 da tabela: os proprios valores f(x_i) = ln x_i
    do i = 1, n_pontos
        diferencas(i, 1) = log(x_tabela(i))
    end do

    ! ---- tabela de diferencas divididas ----
    ! coluna j = diferencas de ordem j-1:
    ! f[x_i,...,x_(i+j-1)] = (f[x_(i+1),...] - f[x_i,...]) / (x_(i+j-1) - x_i)
    do j = 2, n_pontos
        ! cada coluna j tem uma linha a menos que a anterior
        do i = 1, n_pontos - j + 1
            diferencas(i, j) = (diferencas(i+1, j-1) - diferencas(i, j-1)) &
                             / (x_tabela(i+j-1) - x_tabela(i))
        end do
    end do

    open(30, file='outputs/resultados_newton.txt', status='replace')
    write(30,'(a)') 'Interpolacao de Newton para f(x) = ln x, pontos x = 1, 4, 6, 5'
    write(30,'(a)') 'Tabela de diferencas divididas (linha i, ordens 0, 1, 2, ...):'
    ! imprime a tabela linha a linha
    do i = 1, n_pontos
        write(30,'(a,i1,a,4f13.8)') '  i = ', i, ':', (diferencas(i, j), j = 1, n_pontos - i + 1)
    end do
    write(30,'(a)') 'Coeficientes do polinomio (primeira linha): b0, b1, b2, b3'
    write(30,'(4f13.8)') (diferencas(1, j), j = 1, n_pontos)

    ! ---- estimativas de ln 2 com graus crescentes ----
    valor_exato = log(x_estimado)
    write(30,'(a)') ''
    write(30,'(a,f12.8)') 'Valor exato: ln 2 = ', valor_exato
    write(30,'(a)') ' grau     p(2)        erro relativo [%]'
    ! estimativa e erro para polinomios de grau 1, 2 e 3
    do grau = 1, n_pontos - 1
        estimativa = polinomio_newton(grau, x_estimado)
        erro_relativo = 100.0d0*abs(valor_exato - estimativa)/valor_exato
        write(30,'(i5,f14.8,f16.4)') grau, estimativa, erro_relativo
        write(*,'(a,i1,a,f12.8,a,f8.3,a)') 'grau ', grau, ': p(2) = ', estimativa, &
            '   (erro ', erro_relativo, ' %)'
    end do
    close(30)

    ! ---- curvas para o grafico: ln x e os polinomios de grau 1, 2 e 3 ----
    open(20, file='outputs/curvas_newton.dat', status='replace')
    ! curvas de ln(x) e dos tres polinomios para o grafico
    do i = 1, n_curva
        x_curva = 0.5d0 + 6.0d0*(i - 1)/(n_curva - 1)    ! de 0,5 a 6,5
        write(20,'(5f14.8)') x_curva, log(x_curva), polinomio_newton(1, x_curva), &
            polinomio_newton(2, x_curva), polinomio_newton(3, x_curva)
    end do
    close(20)
    write(*,*) 'Resultados em outputs/resultados_newton.txt'

contains

    ! avalia o polinomio de Newton de grau g em x (usa a primeira linha da tabela).
    ! O produto (x - x1)(x - x2)... e acumulado termo a termo.
    real*8 function polinomio_newton(g, x)
        integer, intent(in) :: g
        real*8, intent(in) :: x
        real*8 :: produto                            ! (x - x1)(x - x2)...(x - x_k)
        integer :: k
        polinomio_newton = diferencas(1, 1)          ! termo de grau zero
        produto = 1.0d0
        ! soma os termos de Newton: b_k vezes (x - x_1)...(x - x_k)
        do k = 1, g
            produto = produto*(x - x_tabela(k))
            polinomio_newton = polinomio_newton + diferencas(1, k+1)*produto
        end do
    end function polinomio_newton

end program newton_diferencas
