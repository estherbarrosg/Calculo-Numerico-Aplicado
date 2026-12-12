! =============================================================================
! spline_cubica.f90 - Spline cubica NATURAL por quatro pontos
!
! Pontos: (3; 2,5), (4,5; 1), (7; 2,5), (9; 0,5). Em cada intervalo, a spline
! e um polinomio de grau 3; nas emendas, valor, derivada primeira e derivada
! segunda sao continuos. "Natural": derivada segunda nula nas duas pontas.
!
! Incognitas: as derivadas segundas M_i nos nos. A continuidade da derivada
! primeira em cada no interior i gera uma equacao
!
!   h_(i-1) M_(i-1) + 2 (h_(i-1) + h_i) M_i + h_i M_(i+1)
!        = 6 [ (y_(i+1) - y_i)/h_i - (y_i - y_(i-1))/h_(i-1) ],
!
! um sistema TRIDIAGONAL, resolvido pelo algoritmo de Thomas. Com os M_i, a
! spline num intervalo [x_k, x_(k+1)] de largura h_k e
!
!   s(x) = M_k (x_(k+1) - x)^3/(6 h_k) + M_(k+1) (x - x_k)^3/(6 h_k)
!        + (y_k/h_k - M_k h_k/6)(x_(k+1) - x) + (y_(k+1)/h_k - M_(k+1) h_k/6)(x - x_k).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall spline_cubica.f90 -o spline_cubica
!     ./spline_cubica                  (Windows: .\spline_cubica.exe)
! Saidas: outputs/resultados_spline.txt e outputs/curva_spline.dat
! =============================================================================
program spline_cubica
    implicit none
    integer, parameter :: n_intervalos = 3            ! pontos numerados de 0 a 3
    real*8, parameter :: x_estimado = 5.0d0           ! onde avaliar a spline
    integer, parameter :: n_curva = 121               ! pontos da curva para o grafico
    real*8 :: x_no(0:n_intervalos), y_no(0:n_intervalos)  ! pontos dados
    real*8 :: largura(0:n_intervalos-1)               ! h_k = x_(k+1) - x_k
    real*8 :: derivada2(0:n_intervalos)               ! M_i = s''(x_i)
    ! sistema tridiagonal das incognitas M_1 ... M_(n-1)
    real*8 :: sub(n_intervalos-1), diag(n_intervalos-1), sup(n_intervalos-1)
    real*8 :: direito(n_intervalos-1), incognitas(n_intervalos-1)
    real*8 :: x_curva, derivada_esquerda, derivada_direita
    integer :: i

    ! ---- pontos dados ----
    x_no(0) = 3.0d0
    y_no(0) = 2.5d0
    x_no(1) = 4.5d0
    y_no(1) = 1.0d0
    x_no(2) = 7.0d0
    y_no(2) = 2.5d0
    x_no(3) = 9.0d0
    y_no(3) = 0.5d0
    ! largura de cada intervalo entre nos
    do i = 0, n_intervalos - 1
        largura(i) = x_no(i+1) - x_no(i)
    end do

    ! ---- monta o sistema tridiagonal: uma equacao por no interior ----
    do i = 1, n_intervalos - 1
        sub(i) = largura(i-1)                         ! coeficiente de M_(i-1)
        diag(i) = 2.0d0*(largura(i-1) + largura(i))   ! coeficiente de M_i
        sup(i) = largura(i)                           ! coeficiente de M_(i+1)
        direito(i) = 6.0d0*((y_no(i+1) - y_no(i))/largura(i) &
                          - (y_no(i) - y_no(i-1))/largura(i-1))
    end do
    call thomas(n_intervalos - 1, sub, diag, sup, direito, incognitas)

    ! ---- spline natural: M nas pontas = 0; no interior, a solucao do sistema ----
    derivada2(0) = 0.0d0
    derivada2(n_intervalos) = 0.0d0
    ! copia a solucao do sistema para M_1 ... M_(n-1) (M_0 e M_n ja valem zero)
    do i = 1, n_intervalos - 1
        derivada2(i) = incognitas(i)
    end do

    open(30, file='outputs/resultados_spline.txt', status='replace')
    write(30,'(a)') 'Spline cubica natural pelos pontos (3;2,5) (4,5;1) (7;2,5) (9;0,5)'
    write(30,'(a)') 'Derivadas segundas nos nos (M_i):'
    ! imprime as segundas derivadas nos nos
    do i = 0, n_intervalos
        write(30,'(a,i1,a,f6.2,a,f13.8)') '  M', i, '  (x = ', x_no(i), '):', derivada2(i)
    end do
    write(30,'(a,f6.2,a,f13.8)') 's(', x_estimado, ') = ', spline(x_estimado)

    ! ---- verificacao: a spline passa pelos pontos e s' e continua nas emendas ----
    write(30,'(a)') 'Verificacao nos nos: s(x_i) - y_i'
    ! confere que a spline passa por todos os nos (residuo ~ 0)
    do i = 0, n_intervalos
        write(30,'(a,i1,a,es12.3)') '  no ', i, ': ', spline(x_no(i)) - y_no(i)
    end do
    write(30,'(a)') 'Continuidade de s'' nos nos interiores (esquerda, direita):'
    ! a derivada pelos dois lados de cada no interior deve ser a mesma
    do i = 1, n_intervalos - 1
        derivada_esquerda = derivada_spline(i - 1, x_no(i))   ! pelo intervalo anterior
        derivada_direita = derivada_spline(i, x_no(i))        ! pelo intervalo seguinte
        write(30,'(a,i1,a,2f13.8)') '  no ', i, ': ', derivada_esquerda, derivada_direita
    end do
    close(30)
    write(*,'(a,f6.2,a,f13.8)') 's(', x_estimado, ') = ', spline(x_estimado)

    ! ---- curva para o grafico ----
    open(20, file='outputs/curva_spline.dat', status='replace')
    ! pontos da spline para o grafico
    do i = 1, n_curva
        x_curva = x_no(0) + (x_no(n_intervalos) - x_no(0))*(i - 1)/(n_curva - 1)
        write(20,'(2f14.8)') x_curva, spline(x_curva)
    end do
    close(20)
    write(*,*) 'Resultados em outputs/resultados_spline.txt'

contains

    ! indice k do intervalo [x_k, x_(k+1)] que contem x (as pontas ficam
    ! no primeiro e no ultimo intervalo)
    integer function intervalo_de(x)
        real*8, intent(in) :: x
        integer :: k
        intervalo_de = n_intervalos - 1
        ! procura o primeiro intervalo cujo extremo direito passa de x
        do k = 0, n_intervalos - 1
            ! achou: x esta no intervalo k
            if (x <= x_no(k+1)) then
                intervalo_de = k
                exit
            end if
        end do
    end function intervalo_de

    ! valor da spline em x
    real*8 function spline(x)
        real*8, intent(in) :: x
        integer :: k
        real*8 :: h
        k = intervalo_de(x)
        h = largura(k)
        spline = derivada2(k)*(x_no(k+1) - x)**3/(6.0d0*h) &
               + derivada2(k+1)*(x - x_no(k))**3/(6.0d0*h) &
               + (y_no(k)/h - derivada2(k)*h/6.0d0)*(x_no(k+1) - x) &
               + (y_no(k+1)/h - derivada2(k+1)*h/6.0d0)*(x - x_no(k))
    end function spline

    ! derivada primeira da spline do intervalo k, avaliada em x
    real*8 function derivada_spline(k, x)
        integer, intent(in) :: k
        real*8, intent(in) :: x
        real*8 :: h
        h = largura(k)
        derivada_spline = -derivada2(k)*(x_no(k+1) - x)**2/(2.0d0*h) &
                        + derivada2(k+1)*(x - x_no(k))**2/(2.0d0*h) &
                        + (y_no(k+1) - y_no(k))/h - (derivada2(k+1) - derivada2(k))*h/6.0d0
    end function derivada_spline

    ! algoritmo de Thomas para sistema tridiagonal de ordem m
    ! (a: subdiagonal, b: diagonal, c: superdiagonal, d: lado direito)
    subroutine thomas(m, a, b, c, d, x)
        integer, intent(in) :: m
        real*8, intent(in) :: a(m), c(m)
        real*8, intent(inout) :: b(m), d(m)        ! sao modificados na eliminacao
        real*8, intent(out) :: x(m)
        real*8 :: fator
        integer :: j
        do j = 2, m                                ! eliminacao para frente
            fator = a(j)/b(j-1)
            b(j) = b(j) - fator*c(j-1)
            d(j) = d(j) - fator*d(j-1)
        end do
        x(m) = d(m)/b(m)                           ! substituicao regressiva
        ! substituicao regressiva do algoritmo de Thomas
        do j = m - 1, 1, -1
            x(j) = (d(j) - c(j)*x(j+1))/b(j)
        end do
    end subroutine thomas

end program spline_cubica
