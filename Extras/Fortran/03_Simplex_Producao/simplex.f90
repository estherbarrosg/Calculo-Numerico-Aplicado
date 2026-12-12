! =============================================================================
! simplex.f90 - Plano de producao de lucro maximo pelo metodo SIMPLEX (tableau)
!
! Uma refinaria produz dois tipos de gas: x1 (regular) e x2 (premium), em
! toneladas por semana. Lucro: 150 por t de regular e 175 por t de premium.
!
!   maximizar  Z = 150 x1 + 175 x2
!   sujeito a   7 x1 + 11 x2 <= 77    (gas bruto disponivel, 10^3 m3)
!              10 x1 +  8 x2 <= 80    (horas de producao)
!                 x1         <=  9    (armazenamento do regular, t)
!                        x2  <=  6    (armazenamento do premium, t)
!                 x1, x2 >= 0
!
! Cada restricao "<=" ganha uma variavel de folga s_i >= 0, que vira igualdade.
! O SIMPLEX parte do vertice x = 0 (so as folgas na base) e, a cada iteracao,
! troca uma variavel da base por outra, andando de vertice em vertice da
! regiao viavel sempre aumentando Z, ate que nenhuma troca melhore o lucro.
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall simplex.f90 -o simplex
!     ./simplex                        (Windows: .\simplex.exe)
! Saidas: outputs/resultados.txt e outputs/caminho_simplex.dat
! =============================================================================
program simplex
    implicit none
    ! ---------------- dimensoes do problema ----------------
    integer, parameter :: n_restricoes = 4          ! linhas de restricao (m)
    integer, parameter :: n_variaveis = 2           ! variaveis de decisao (x1, x2)
    ! colunas do tableau: x1, x2, folgas s1..s4 e o lado direito (b)
    integer, parameter :: n_colunas = n_variaveis + n_restricoes + 1
    integer, parameter :: linha_z = n_restricoes + 1  ! ultima linha: funcao objetivo
    real*8, parameter :: tolerancia = 1.0d-9        ! "zero" numerico
    integer, parameter :: max_iteracoes = 50        ! limite de seguranca
    ! ---------------- variaveis ----------------
    real*8 :: tableau(linha_z, n_colunas)           ! tableau do SIMPLEX
    integer :: variavel_basica(n_restricoes)        ! coluna da variavel basica de cada linha
    real*8 :: solucao(n_variaveis)                  ! x1, x2 no vertice atual [t]
    integer :: coluna_entra, linha_sai, iteracao

    call montar_tableau()
    open(30, file='outputs/resultados.txt', status='replace')
    open(20, file='outputs/caminho_simplex.dat', status='replace')
    write(30,'(a)') 'SIMPLEX: maximizar Z = 150 x1 + 175 x2 (plano de producao)'
    write(30,'(a)') 'Colunas do tableau: x1  x2  s1  s2  s3  s4 | b'
    call imprimir_tableau(0)
    call registrar_vertice(0)

    ! ---- laco do SIMPLEX: uma troca de base por iteracao ----
    iteracao = 0
    ! cada volta e uma iteracao do SIMPLEX: escolhe o pivo e troca uma variavel da base
    do
        coluna_entra = coluna_que_entra()
        if (coluna_entra == 0) exit                 ! nenhum custo negativo: e o otimo
        linha_sai = linha_que_sai(coluna_entra)
        if (linha_sai == 0) then                    ! nenhuma restricao limita: Z infinito
            write(30,'(a)') 'Problema ILIMITADO: Z cresce sem limite.'
            close(30)
            stop 'problema ilimitado'
        end if
        call pivotear(linha_sai, coluna_entra)
        iteracao = iteracao + 1
        write(30,'(a,i2,a,i2,a,i2)') 'Iteracao ', iteracao, ': entra a coluna ', &
            coluna_entra, ' e sai a linha ', linha_sai
        call imprimir_tableau(iteracao)
        call registrar_vertice(iteracao)
        if (iteracao >= max_iteracoes) exit
    end do

    ! ---- resposta: variaveis basicas valem o lado direito; as outras, zero ----
    call ler_solucao()
    write(30,'(a)') ''
    write(30,'(a,i2,a)') 'Otimo encontrado em ', iteracao, ' iteracoes:'
    write(30,'(a,f10.5,a)') '  x1 (regular) = ', solucao(1), ' t'
    write(30,'(a,f10.5,a)') '  x2 (premium) = ', solucao(2), ' t'
    write(30,'(a,f12.5)')   '  Z (lucro)    = ', tableau(linha_z, n_colunas)
    write(30,'(a)') 'Folgas no otimo (sobra de cada recurso):'
    call imprimir_folgas()
    close(20)
    close(30)
    write(*,'(a,2f10.5,a,f12.5)') 'x1, x2 = ', solucao(1), solucao(2), &
        '   Z = ', tableau(linha_z, n_colunas)
    write(*,*) 'Resultados em outputs/resultados.txt'

contains

    ! monta o tableau inicial: restricoes com folgas e a linha Z - c.x = 0
    subroutine montar_tableau()
        integer :: i, j
        ! zera o tableau inteiro antes de preencher
        do i = 1, linha_z
            ! (todas as colunas de cada linha)
            do j = 1, n_colunas
                tableau(i, j) = 0.0d0
            end do
        end do
        ! restricao 1: gas bruto
        tableau(1, 1) = 7.0d0
        tableau(1, 2) = 11.0d0
        tableau(1, n_colunas) = 77.0d0
        ! restricao 2: horas de producao
        tableau(2, 1) = 10.0d0
        tableau(2, 2) = 8.0d0
        tableau(2, n_colunas) = 80.0d0
        ! restricoes 3 e 4: armazenamento
        tableau(3, 1) = 1.0d0
        tableau(3, n_colunas) = 9.0d0
        tableau(4, 2) = 1.0d0
        tableau(4, n_colunas) = 6.0d0
        ! folga s_i (coluna n_variaveis + i) com coeficiente 1 na linha i;
        ! no vertice inicial x = 0, as folgas sao as variaveis basicas
        do i = 1, n_restricoes
            tableau(i, n_variaveis + i) = 1.0d0
            variavel_basica(i) = n_variaveis + i
        end do
        ! linha da funcao objetivo: Z - 150 x1 - 175 x2 = 0
        tableau(linha_z, 1) = -150.0d0
        tableau(linha_z, 2) = -175.0d0
    end subroutine montar_tableau

    ! coluna que entra: coeficiente MAIS NEGATIVO da linha de Z (maior ganho
    ! de Z por unidade). Devolve 0 se nao houver negativo (otimo).
    integer function coluna_que_entra()
        real*8 :: mais_negativo
        integer :: j
        coluna_que_entra = 0
        mais_negativo = -tolerancia
        ! procura, na linha de Z, o custo reduzido mais negativo
        do j = 1, n_colunas - 1
            ! achou um mais negativo: essa coluna passa a ser a candidata a entrar
            if (tableau(linha_z, j) < mais_negativo) then
                mais_negativo = tableau(linha_z, j)
                coluna_que_entra = j
            end if
        end do
    end function coluna_que_entra

    ! linha que sai: menor razao b_i / a_ij entre as linhas com a_ij > 0
    ! (a restricao que primeiro "trava" o crescimento da variavel que entra).
    ! Devolve 0 se nenhuma linha limita (problema ilimitado).
    integer function linha_que_sai(coluna)
        integer, intent(in) :: coluna
        real*8 :: razao, menor_razao
        integer :: i
        linha_que_sai = 0
        menor_razao = 0.0d0
        ! teste da razao minima: so linhas com coeficiente positivo na coluna que entra
        do i = 1, n_restricoes
            ! coeficiente positivo: a razao (lado direito / coeficiente) limita o quanto a variavel cresce
            if (tableau(i, coluna) > tolerancia) then
                razao = tableau(i, n_colunas)/tableau(i, coluna)
                ! primeira razao valida ou razao menor que a melhor ate agora
                if (linha_que_sai == 0 .or. razao < menor_razao) then
                    linha_que_sai = i
                    menor_razao = razao
                end if
            end if
        end do
    end function linha_que_sai

    ! pivoteamento de Gauss-Jordan: a coluna que entra vira um vetor unitario
    subroutine pivotear(linha, coluna)
        integer, intent(in) :: linha, coluna
        real*8 :: pivo, fator
        integer :: i, j
        pivo = tableau(linha, coluna)
        do j = 1, n_colunas                         ! divide a linha do pivo pelo pivo
            tableau(linha, j) = tableau(linha, j)/pivo
        end do
        do i = 1, linha_z                           ! zera a coluna nas outras linhas
            ! a linha do pivo ja foi normalizada; todas as outras sao eliminadas
            if (i /= linha) then
                fator = tableau(i, coluna)
                ! linha i <- linha i - fator * linha do pivo
                do j = 1, n_colunas
                    tableau(i, j) = tableau(i, j) - fator*tableau(linha, j)
                end do
            end if
        end do
        variavel_basica(linha) = coluna             ! troca de base
    end subroutine pivotear

    ! valores de x1 e x2 no vertice atual (fora da base, a variavel vale zero)
    subroutine ler_solucao()
        integer :: i, j
        ! variaveis fora da base valem zero
        do j = 1, n_variaveis
            solucao(j) = 0.0d0
        end do
        ! cada variavel basica vale o lado direito da sua linha
        do i = 1, n_restricoes
            ! so interessam as variaveis de decisao (as folgas sao tratadas a parte)
            if (variavel_basica(i) <= n_variaveis) then
                solucao(variavel_basica(i)) = tableau(i, n_colunas)
            end if
        end do
    end subroutine ler_solucao

    ! grava o vertice atual (iteracao, x1, x2, Z) para o grafico
    subroutine registrar_vertice(numero)
        integer, intent(in) :: numero
        call ler_solucao()
        write(20,'(i4,3f14.6)') numero, solucao(1), solucao(2), tableau(linha_z, n_colunas)
    end subroutine registrar_vertice

    subroutine imprimir_tableau(numero)
        integer, intent(in) :: numero
        integer :: i, j
        write(30,'(a,i2,a)') '--- tableau da iteracao ', numero, ' ---'
        ! imprime o tableau linha a linha
        do i = 1, linha_z
            write(30,'(7f11.4)') (tableau(i, j), j = 1, n_colunas)
        end do
    end subroutine imprimir_tableau

    ! folga de cada restricao: s_i e basica -> lado direito; fora da base -> 0
    subroutine imprimir_folgas()
        real*8 :: folga
        integer :: i, k
        ! uma folga por restricao
        do k = 1, n_restricoes
            folga = 0.0d0
            ! procura se a folga k esta na base (em qual linha)
            do i = 1, n_restricoes
                if (variavel_basica(i) == n_variaveis + k) folga = tableau(i, n_colunas)
            end do
            write(30,'(a,i1,a,f10.5)') '  s', k, ' = ', folga
        end do
    end subroutine imprimir_folgas

end program simplex
