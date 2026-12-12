! =============================================================================
! integracao.f90 - Regras compostas do trapezio e de Simpson 1/3
!
! Parte A (validacao): integral de sen(x) em [0, pi] = 2, com n = 4, 8, 16, 32.
!          As razoes entre erros consecutivos mostram a ordem (4 -> ordem 2;
!          16 -> ordem 4).
! Parte B (aplicacao): energia gerada por um painel solar ao longo do dia,
!          E = integral de P(t) dt, a partir de medicoes horarias (inputs/painel.dat),
!          lidas sem saber antes quantas linhas o arquivo tem.
! As duas partes usam as MESMAS funcoes trapezio e simpson, que recebem os
! valores f(0), ..., f(n) num vetor e o passo h.
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall integracao.f90 -o integracao
!     ./integracao                 (Windows: .\integracao.exe)
! Saida: outputs/resultados.txt e outputs/refinamento.dat
! =============================================================================
program integracao
    implicit none
    real*8, parameter :: pi = 4.0d0*atan(1.0d0)
    integer, parameter :: nmax = 200
    real*8 :: fv(0:nmax), tp(0:nmax), pp(0:nmax)
    real*8 :: h, it(4), is(4)
    integer :: n, k, i, m, ios

    open(30, file='outputs/resultados.txt', status='replace')
    open(20, file='outputs/refinamento.dat', status='replace')

    ! ===== Parte A: sen(x) em [0, pi], exata = 2 =====
    write(30,'(a)') 'Parte A - integral de sen(x) em [0, pi] (exata = 2)'
    write(30,'(a4,4a15)') 'n', 'trapezio', 'erro', 'Simpson', 'erro'
    ! dobra n a cada volta para medir a razao entre erros sucessivos
    do k = 1, 4
        n = 4*2**(k-1)                  ! n = 4, 8, 16, 32
        h = pi/n
        ! tabela de f(x) = sen(x) nos n+1 pontos
        do i = 0, n
            fv(i) = sin(i*h)            ! valores da funcao nos n+1 pontos
        end do
        it(k) = trapezio(n, h, fv)
        is(k) = simpson(n, h, fv)
        write(30,'(i4,f15.10,es15.4,f15.10,es15.4)') n, it(k), it(k) - 2.0d0, is(k), is(k) - 2.0d0
        write(20,*) h, abs(it(k) - 2.0d0), abs(is(k) - 2.0d0)
    end do
    close(20)
    write(30,'(a)') 'Razoes entre erros consecutivos (n -> 2n):'
    ! razao entre erros sucessivos: ~4 no trapezio e ~16 no Simpson
    do k = 1, 3
        write(30,'(a,i3,a,i3,a,f8.3,a,f8.3)') '  n = ', 4*2**(k-1), ' -> ', 4*2**k, &
            ':  trapezio ', (it(k) - 2.0d0)/(it(k+1) - 2.0d0), &
            '   Simpson ', (is(k) - 2.0d0)/(is(k+1) - 2.0d0)
    end do

    ! ===== Parte B: energia do painel solar a partir de dados =====
    open(10, file='inputs/painel.dat', status='old')
    m = 0
    ! le ate o fim do arquivo, sem saber antes quantas linhas ha
    do
        read(10,*,iostat=ios) tp(m), pp(m)
        if (ios /= 0) exit              ! fim do arquivo (ou erro de leitura)
        m = m + 1
        if (m > nmax) exit              ! protege o tamanho dos vetores
    end do
    close(10)
    n = m - 1                           ! n = numero de INTERVALOS
    h = tp(1) - tp(0)                   ! espacamento (supoe medicoes igualmente espacadas)
    write(30,'(a)') ''
    write(30,'(a)') 'Parte B - energia do painel solar (t em h, P em W)'
    write(30,'(a,i4,a,i4,a,f6.2,a)') '  pontos lidos = ', m, ' | intervalos = ', n, ' | h = ', h, ' h'
    write(30,'(a,f10.2,a)') '  E trapezio = ', trapezio(n, h, pp), ' Wh'
    ! Simpson 1/3 exige numero par de intervalos
    if (mod(n,2) /= 0) then
        write(30,'(a)') '  n impar: Simpson 1/3 nao se aplica.'
    else
        write(30,'(a,f10.2,a)') '  E Simpson  = ', simpson(n, h, pp), ' Wh'
        write(30,'(a,f10.3,a)') '  E Simpson  = ', simpson(n, h, pp)*3600.0d0/1.0d6, ' MJ'
    end if
    close(30)

    write(*,'(a,f14.10)') 'Parte A, Simpson n = 32: ', is(4)
    write(*,'(a,f10.2,a)') 'Parte B, E trapezio = ', trapezio(n, h, pp), ' Wh'
    write(*,'(a)') 'Relatorio completo em outputs/resultados.txt'

contains
    ! Trapezio composto: (h/2) [f0 + 2 (f1 + ... + f_{n-1}) + fn]
    real*8 function trapezio(n, dx, v)
        integer, intent(in) :: n
        real*8, intent(in)  :: dx, v(0:n)
        integer :: i
        trapezio = v(0) + v(n)          ! FORA do laco: extremos, peso 1
        ! pontos internos entram com peso 2
        do i = 1, n-1
            trapezio = trapezio + 2.0d0*v(i)   ! DENTRO: internos, peso 2
        end do
        trapezio = dx/2.0d0*trapezio     ! DEPOIS: fator comum, uma vez so
    end function trapezio

    ! Simpson 1/3 composto (n par): (h/3) [f0 + 4 (impares) + 2 (pares internos) + fn]
    real*8 function simpson(n, dx, v)
        integer, intent(in) :: n
        real*8, intent(in)  :: dx, v(0:n)
        integer :: i
        simpson = v(0) + v(n)
        do i = 1, n-1, 2                ! indices impares: peso 4
            simpson = simpson + 4.0d0*v(i)
        end do
        do i = 2, n-2, 2                ! indices pares internos: peso 2
            simpson = simpson + 2.0d0*v(i)
        end do
        simpson = dx/3.0d0*simpson
    end function simpson
end program integracao
