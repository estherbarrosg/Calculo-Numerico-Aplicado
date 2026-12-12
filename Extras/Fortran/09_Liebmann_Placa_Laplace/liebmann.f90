! =============================================================================
! liebmann.f90 - Temperatura em regime permanente numa placa quadrada:
!                equacao de Laplace pelo metodo de Liebmann (Gauss-Seidel com
!                sobre-relaxacao), com contorno de Dirichlet e de Neumann
!
! Placa quadrada de lado 1 m, sem geracao de calor: d2T/dx2 + d2T/dy2 = 0.
! Malha de (n+1) x (n+1) nos, (i, j) = (0..n, 0..n), espacamento igual em x e y.
! Diferencas finitas centradas: cada no interior e a MEDIA dos 4 vizinhos,
!     T(i,j) = [T(i+1,j) + T(i-1,j) + T(i,j+1) + T(i,j-1)] / 4.
! Liebmann: varre a malha atualizando cada no com o valor novo (Gauss-Seidel)
! e mistura com o valor antigo pelo fator de relaxacao lambda:
!     T_novo = lambda*(media) + (1 - lambda)*T_antigo,    1 <= lambda < 2.
!
! Contornos: topo a 100 C; base e lateral esquerda a 0 C. Lateral direita:
!   caso 1 (Dirichlet): T = 0 C;
!   caso 2 (Neumann):   isolada, dT/dx = 0, imposta com um no "fantasma"
!                       espelhado: T(n+1, j) = T(n-1, j).
! Para cada caso, o programa resolve com varios lambdas, inclusive o otimo
! teorico lambda* = 2/(1 + sin(pi/n)), e compara o numero de iteracoes.
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -O2 -Wall liebmann.f90 -o liebmann
!     ./liebmann                       (Windows: .\liebmann.exe)
! Saidas: outputs/resultados.txt, outputs/placa_dirichlet.dat e
!         outputs/placa_neumann.dat
! =============================================================================
program liebmann
    implicit none
    ! ---------------- dados do problema ----------------
    integer, parameter :: n = 20                   ! intervalos por lado (21 x 21 nos)
    real*8, parameter :: lado = 1.0d0              ! lado da placa [m]
    real*8, parameter :: t_topo = 100.0d0          ! temperatura do topo [C]
    real*8, parameter :: t_frio = 0.0d0            ! base e esquerda (e direita no caso 1) [C]
    ! ---------------- parametros do metodo ----------------
    real*8, parameter :: tolerancia = 1.0d-6       ! maior variacao numa varredura [C]
    integer, parameter :: max_iteracoes = 20000    ! limite de seguranca
    integer, parameter :: n_lambdas = 4
    ! ---------------- variaveis ----------------
    real*8 :: temperatura(0:n, 0:n)                ! T(i, j) [C]
    real*8 :: lambdas(n_lambdas)                   ! fatores de relaxacao testados
    real*8 :: pi
    integer :: iteracoes, caso, k

    pi = 4.0d0*atan(1.0d0)
    lambdas(1) = 1.0d0                             ! Gauss-Seidel puro
    lambdas(2) = 1.5d0
    lambdas(3) = 2.0d0/(1.0d0 + sin(pi/n))         ! otimo teorico (~1,73 para n = 20)
    lambdas(4) = 1.9d0

    open(30, file='outputs/resultados.txt', status='replace')
    write(30,'(a,i3,a,i3,a)') 'Liebmann: placa quadrada com ', n + 1, ' x ', n + 1, ' nos'
    write(30,'(a,es9.1,a)') 'Criterio de parada: maior variacao < ', tolerancia, ' C'
    write(30,'(a,f8.5)') 'lambda otimo teorico = 2/(1 + sin(pi/n)) = ', lambdas(3)

    ! caso 1: Dirichlet na lateral direita; caso 2: Neumann (isolada)
    do caso = 1, 2
        write(30,'(a)') ''
        ! titulo do caso no relatorio
        if (caso == 1) then
            write(30,'(a)') 'Caso 1: lateral direita a 0 C (Dirichlet)'
        else
            write(30,'(a)') 'Caso 2: lateral direita isolada (Neumann)'
        end if
        write(30,'(a)') '   lambda   iteracoes   T(centro) [C]   T(direita, meio) [C]'
        ! resolve o caso com cada fator de relaxacao
        do k = 1, n_lambdas
            call resolver(caso, lambdas(k), iteracoes)
            write(30,'(f9.5,i12,f16.6,f20.6)') lambdas(k), iteracoes, &
                temperatura(n/2, n/2), temperatura(n, n/2)
        end do
        ! a solucao gravada e a do ultimo lambda (todas iguais dentro da tolerancia)
        if (caso == 1) then
            call gravar_malha('outputs/placa_dirichlet.dat')
        else
            call gravar_malha('outputs/placa_neumann.dat')
        end if
    end do
    close(30)
    write(*,*) 'Resultados em outputs/resultados.txt'

contains

    ! resolve a placa para um caso de contorno e um lambda; devolve as iteracoes
    subroutine resolver(caso_contorno, lambda, contador)
        integer, intent(in) :: caso_contorno
        real*8, intent(in) :: lambda
        integer, intent(out) :: contador
        real*8 :: media, valor_novo, variacao, maior_variacao
        integer :: i, j

        ! chute inicial (0 C) e contornos fixos: refeitos a cada chamada
        do j = 0, n
            ! todos os nos comecam na temperatura fria
            do i = 0, n
                temperatura(i, j) = t_frio
            end do
        end do
        ! depois, a borda do topo recebe a temperatura quente
        do i = 0, n
            temperatura(i, n) = t_topo                 ! topo (j = n)
        end do

        contador = 0
        ! cada volta e uma varredura completa da malha
        do
            contador = contador + 1
            maior_variacao = 0.0d0                     ! zera a cada varredura completa
            ! percorre as linhas interiores da malha
            do j = 1, n - 1
                ! nos interiores: media dos 4 vizinhos, relaxada
                do i = 1, n - 1
                    media = (temperatura(i+1, j) + temperatura(i-1, j) &
                           + temperatura(i, j+1) + temperatura(i, j-1))/4.0d0
                    valor_novo = lambda*media + (1.0d0 - lambda)*temperatura(i, j)
                    variacao = abs(valor_novo - temperatura(i, j))
                    if (variacao > maior_variacao) maior_variacao = variacao
                    temperatura(i, j) = valor_novo     ! Gauss-Seidel: usa o novo ja
                end do
                ! caso 2: no da borda direita isolada, com o fantasma T(n+1,j) = T(n-1,j)
                if (caso_contorno == 2) then
                    media = (2.0d0*temperatura(n-1, j) &
                           + temperatura(n, j+1) + temperatura(n, j-1))/4.0d0
                    valor_novo = lambda*media + (1.0d0 - lambda)*temperatura(n, j)
                    variacao = abs(valor_novo - temperatura(n, j))
                    if (variacao > maior_variacao) maior_variacao = variacao
                    temperatura(n, j) = valor_novo
                end if
            end do
            if (maior_variacao < tolerancia .or. contador >= max_iteracoes) exit
        end do
    end subroutine resolver

    ! grava x, y, T (uma linha por no, linha em branco entre fileiras de y)
    subroutine gravar_malha(arquivo)
        character(len=*), intent(in) :: arquivo
        integer :: i, j
        open(20, file=arquivo, status='replace')
        ! grava a malha inteira (x, y, T) para o mapa de cores
        do j = 0, n
            ! um ponto por coluna da linha j
            do i = 0, n
                write(20,'(3f12.6)') lado*i/n, lado*j/n, temperatura(i, j)
            end do
            write(20,*)
        end do
        close(20)
    end subroutine gravar_malha

end program liebmann
