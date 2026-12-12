! =============================================================================
! gradiente_conjugado.f90 - Equilibrio de um sistema de molas pelo minimo da
!                           energia potencial: aclive maximo x gradiente conjugado
!
! Tres blocos estao ligados em serie a uma parede por tres molas, e uma forca
! puxa o ultimo bloco. O equilibrio e o ponto de minimo da energia potencial
!
!     Pi(x) = 1/2 x'Kx - f'x ,     cujo gradiente e   g(x) = Kx - f .
!
! No minimo, g = 0, ou seja, Kx = f: minimizar Pi e o mesmo que resolver o
! sistema linear. O programa minimiza Pi por dois metodos e compara quantas
! iteracoes cada um precisa:
!   metodo 1: aclive maximo     (direcao = -gradiente, passo otimo exato)
!   metodo 2: gradiente conjugado de Fletcher-Reeves
! Os dois usam a MESMA rotina: o aclive maximo e o gradiente conjugado com
! beta = 0 (a direcao anterior e esquecida a cada passo).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall gradiente_conjugado.f90 -o gradiente_conjugado
!     ./gradiente_conjugado            (Windows: .\gradiente_conjugado.exe)
! Saidas: outputs/resultados.txt, outputs/historico_aclive.dat e
!         outputs/historico_conjugado.dat
! =============================================================================
program gradiente_conjugado
    implicit none
    ! ---------------- dados do problema ----------------
    integer, parameter :: n_blocos = 3             ! numero de incognitas (deslocamentos)
    real*8, parameter :: k_mola1 = 50.0d0          ! rigidez parede - bloco 1 [N/mm]
    real*8, parameter :: k_mola2 = 5.0d0           ! rigidez bloco 1 - bloco 2 [N/mm]
    real*8, parameter :: k_mola3 = 2.0d0           ! rigidez bloco 2 - bloco 3 [N/mm]
    real*8, parameter :: forca_externa = 10.0d0    ! forca que puxa o bloco 3 [N]
    ! ---------------- parametros dos metodos ----------------
    real*8, parameter :: tolerancia = 1.0d-8       ! criterio de parada: |g| < tol [N]
    integer, parameter :: max_iteracoes = 10000    ! limite de seguranca
    ! ---------------- variaveis ----------------
    real*8 :: rigidez(n_blocos, n_blocos)          ! matriz de rigidez K [N/mm]
    real*8 :: forcas(n_blocos)                     ! vetor de forcas f [N]
    real*8 :: deslocamento(n_blocos)               ! solucao x de cada metodo [mm]
    real*8 :: deslocamento_exato(n_blocos)         ! solucao exata [mm]
    real*8 :: erro_maximo                          ! maior |x - x_exato| [mm]
    integer :: iteracoes(2)                        ! iteracoes de cada metodo
    integer :: contador                            ! iteracoes do metodo atual
    integer :: metodo, i, j

    ! ---- monta K (tridiagonal) e f ----
    ! linha i de K = equilibrio de forcas no bloco i
    do i = 1, n_blocos
        forcas(i) = 0.0d0
        ! zera a linha i de K (os termos nao nulos sao preenchidos abaixo)
        do j = 1, n_blocos
            rigidez(i, j) = 0.0d0
        end do
    end do
    rigidez(1, 1) = k_mola1 + k_mola2              ! bloco 1: molas 1 e 2
    rigidez(1, 2) = -k_mola2
    rigidez(2, 1) = -k_mola2
    rigidez(2, 2) = k_mola2 + k_mola3              ! bloco 2: molas 2 e 3
    rigidez(2, 3) = -k_mola3
    rigidez(3, 2) = -k_mola3
    rigidez(3, 3) = k_mola3                        ! bloco 3: so a mola 3
    forcas(n_blocos) = forca_externa

    ! ---- solucao exata: em serie, cada mola transmite a mesma forca ----
    ! alongamento da mola i = F/k_i; o deslocamento do bloco soma os alongamentos
    deslocamento_exato(1) = forca_externa/k_mola1
    deslocamento_exato(2) = deslocamento_exato(1) + forca_externa/k_mola2
    deslocamento_exato(3) = deslocamento_exato(2) + forca_externa/k_mola3

    open(30, file='outputs/resultados.txt', status='replace')
    write(30,'(a)') 'Equilibrio de tres molas em serie: minimo de Pi(x) = 1/2 xKx - fx'
    write(30,'(a)') 'Matriz de rigidez K [N/mm]:'
    ! imprime K linha a linha
    do i = 1, n_blocos
        write(30,'(3f10.3)') (rigidez(i, j), j = 1, n_blocos)
    end do
    write(30,'(a,3f10.3)') 'Forcas f [N]: ', (forcas(i), i = 1, n_blocos)
    write(30,'(a,3f12.6)') 'Solucao exata x [mm]: ', (deslocamento_exato(i), i = 1, n_blocos)
    write(30,'(a)') ''

    ! ---- os dois metodos, com a mesma rotina ----
    do metodo = 1, 2
        ! cada metodo grava o seu proprio historico de convergencia
        if (metodo == 1) then
            open(20, file='outputs/historico_aclive.dat', status='replace')
            write(30,'(a)') 'Metodo 1: aclive maximo (beta = 0)'
        else
            open(20, file='outputs/historico_conjugado.dat', status='replace')
            write(30,'(a)') 'Metodo 2: gradiente conjugado (Fletcher-Reeves)'
        end if
        call minimizar(metodo, deslocamento, contador)
        close(20)
        iteracoes(metodo) = contador

        ! erro em relacao a solucao exata
        erro_maximo = 0.0d0
        ! maior diferenca, componente a componente, entre o numerico e o exato
        do i = 1, n_blocos
            erro_maximo = max(erro_maximo, abs(deslocamento(i) - deslocamento_exato(i)))
        end do
        write(30,'(a,i6)')       '  iteracoes            = ', iteracoes(metodo)
        write(30,'(a,3f12.6)')   '  x [mm]               = ', (deslocamento(i), i = 1, n_blocos)
        write(30,'(a,es12.3)')   '  max |x - x_exato|    = ', erro_maximo
        write(30,'(a,f12.6,a)')  '  energia potencial Pi = ', energia_potencial(deslocamento), ' N mm'
        write(30,'(a)') ''
    end do
    write(30,'(a,f8.1)') 'Razao entre as iteracoes (aclive / conjugado) = ', &
        dble(iteracoes(1))/dble(iteracoes(2))
    close(30)
    write(*,'(a,i6,a,i6)') 'Iteracoes: aclive maximo = ', iteracoes(1), &
        '   gradiente conjugado = ', iteracoes(2)
    write(*,*) 'Resultados em outputs/resultados.txt'

contains

    ! -------------------------------------------------------------------------
    ! minimizar: aclive maximo (metodo = 1) ou gradiente conjugado (metodo = 2),
    ! partindo de x = 0. Grava na unidade 20: iteracao, |g| e x do bloco 3.
    ! -------------------------------------------------------------------------
    subroutine minimizar(metodo, x, contador)
        integer, intent(in)  :: metodo
        real*8, intent(out)  :: x(n_blocos)
        integer, intent(out) :: contador
        real*8 :: gradiente(n_blocos)              ! g = Kx - f
        real*8 :: direcao(n_blocos)                ! direcao de busca d
        real*8 :: k_vezes_direcao(n_blocos)        ! produto K d
        real*8 :: alfa                             ! passo otimo ao longo de d
        real*8 :: beta                             ! peso da direcao anterior
        real*8 :: g_quadrado, g_quadrado_novo      ! g.g antes e depois do passo
        integer :: i

        ! chute inicial: blocos na posicao de repouso (x = 0), entao g = -f
        do i = 1, n_blocos
            x(i) = 0.0d0
            gradiente(i) = -forcas(i)
            direcao(i) = -gradiente(i)             ! primeira direcao: -gradiente
        end do
        g_quadrado = produto_escalar(gradiente, gradiente)
        contador = 0
        write(20,'(i6,es14.5,f14.8)') contador, sqrt(g_quadrado), x(n_blocos)

        ! repete ate o gradiente ficar praticamente nulo (minimo da energia)
        do while (sqrt(g_quadrado) > tolerancia .and. contador < max_iteracoes)
            ! passo otimo exato para uma funcao quadratica: alfa = g.g / (d.K.d)
            call produto_matriz_vetor(direcao, k_vezes_direcao)
            alfa = g_quadrado/produto_escalar(direcao, k_vezes_direcao)
            ! anda ao longo de d e atualiza g sem recalcular Kx - f:
            ! g(x + alfa d) = g(x) + alfa K d
            do i = 1, n_blocos
                x(i) = x(i) + alfa*direcao(i)
                gradiente(i) = gradiente(i) + alfa*k_vezes_direcao(i)
            end do
            g_quadrado_novo = produto_escalar(gradiente, gradiente)
            ! nova direcao: d = -g + beta*d
            if (metodo == 1) then
                beta = 0.0d0                       ! aclive maximo: so o gradiente
            else
                beta = g_quadrado_novo/g_quadrado  ! Fletcher-Reeves
            end if
            ! nova direcao de busca: menos o gradiente mais beta vezes a direcao anterior
            do i = 1, n_blocos
                direcao(i) = -gradiente(i) + beta*direcao(i)
            end do
            g_quadrado = g_quadrado_novo           ! guarda para a proxima volta
            contador = contador + 1
            write(20,'(i6,es14.5,f14.8)') contador, sqrt(g_quadrado), x(n_blocos)
        end do
    end subroutine minimizar

    ! produto K*v (K e a matriz de rigidez do programa principal)
    subroutine produto_matriz_vetor(v, resultado)
        real*8, intent(in)  :: v(n_blocos)
        real*8, intent(out) :: resultado(n_blocos)
        integer :: i, j
        ! produto K v: linha i de K vezes o vetor v
        do i = 1, n_blocos
            resultado(i) = 0.0d0                   ! acumulador: zera antes de somar
            ! soma os termos da linha i
            do j = 1, n_blocos
                resultado(i) = resultado(i) + rigidez(i, j)*v(j)
            end do
        end do
    end subroutine produto_matriz_vetor

    ! produto escalar u.v
    real*8 function produto_escalar(u, v)
        real*8, intent(in) :: u(n_blocos), v(n_blocos)
        integer :: i
        produto_escalar = 0.0d0
        ! soma dos produtos componente a componente
        do i = 1, n_blocos
            produto_escalar = produto_escalar + u(i)*v(i)
        end do
    end function produto_escalar

    ! energia potencial Pi(x) = 1/2 x.Kx - f.x  [N mm]
    real*8 function energia_potencial(x)
        real*8, intent(in) :: x(n_blocos)
        real*8 :: k_vezes_x(n_blocos)
        call produto_matriz_vetor(x, k_vezes_x)
        energia_potencial = 0.5d0*produto_escalar(x, k_vezes_x) - produto_escalar(forcas, x)
    end function energia_potencial

end program gradiente_conjugado
