! =============================================================================
! razao_aurea.f90 - Espessura otima de isolamento termico (razao aurea)
!
! Mesmo problema da Atividade Pratica 07 (Python), agora em Fortran:
! minimizar C(e) = C_E(e) + C_I(e), o custo da energia perdida mais o custo do
! isolante, para e em [0; 0,12] m, pelo metodo da razao aurea.
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall razao_aurea.f90 -o razao_aurea
!     ./razao_aurea                (Windows: .\razao_aurea.exe)
! Saida: outputs/resultados.txt e outputs/convergencia.dat
! =============================================================================
program razao_aurea
    implicit none
    ! ---- dados do problema (Tabela 1 da Atividade 07) ----
    real*8, parameter :: pi   = 4.0d0*atan(1.0d0)
    real*8, parameter :: r1   = 0.040d0     ! raio externo do tubo [m]
    real*8, parameter :: comp = 20.0d0      ! comprimento da tubulacao [m]
    real*8, parameter :: ti   = 180.0d0     ! temperatura na interface [C]
    real*8, parameter :: tinf = 40.0d0      ! temperatura ambiente [C]
    real*8, parameter :: kiso = 0.045d0     ! condutividade do isolante [W/(m K)]
    real*8, parameter :: hconv = 12.0d0     ! coeficiente de conveccao [W/(m2 K)]
    real*8, parameter :: tempo = 30000.0d0  ! tempo de operacao [h]
    real*8, parameter :: pe   = 0.70d0      ! preco da energia [R$/kWh]
    real*8, parameter :: ci   = 9000.0d0    ! custo do isolante [R$/m3]
    ! ---- parametros do metodo ----
    real*8, parameter :: emin = 0.0d0, emax = 0.12d0   ! intervalo [m]
    real*8, parameter :: tol  = 1.0d-6                 ! largura final [m]
    integer, parameter :: maxit = 200                  ! limite de iteracoes
    real*8 :: tau, a, b, x1, x2, f1, f2, eotimo, cotimo
    integer :: it, naval

    tau = (sqrt(5.0d0) - 1.0d0)/2.0d0

    open(30, file='outputs/resultados.txt', status='replace')
    open(20, file='outputs/convergencia.dat', status='replace')
    write(30,'(a)') 'Razao aurea em Fortran - espessura otima de isolamento'
    write(30,'(a,f12.4,a)') 'Conferencia em e = 0: q = ', perda(0.0d0), ' W/m'
    write(30,'(a,f12.4,a)') 'esperado (Ti - Tinf) 2 pi h r1 = ', (ti - tinf)*2.0d0*pi*hconv*r1, ' W/m'
    write(30,'(a)') ' iter       a [m]       b [m]    (a+b)/2 [m]    b - a [m]  avaliacoes'

    ! ---- pontos iniciais: duas avaliacoes de C ----
    a = emin
    b = emax
    x1 = b - tau*(b - a)
    x2 = a + tau*(b - a)
    f1 = custo(x1)
    f2 = custo(x2)
    naval = 2
    it = 0
    write(30,'(i5,3f12.6,es13.3,i12)') it, a, b, (a + b)/2.0d0, b - a, naval
    write(20,*) it, b - a

    ! ---- laco: cada iteracao reaproveita um ponto e avalia C uma vez ----
    do while (b - a > tol .and. it < maxit)
        it = it + 1
        if (f1 > f2) then              ! minimo em [x1, b]
            a  = x1
            x1 = x2
            f1 = f2
            x2 = a + tau*(b - a)
            f2 = custo(x2)
        else                           ! minimo em [a, x2]
            b  = x2
            x2 = x1
            f2 = f1
            x1 = b - tau*(b - a)
            f1 = custo(x1)
        end if
        naval = naval + 1
        write(30,'(i5,3f12.6,es13.3,i12)') it, a, b, (a + b)/2.0d0, b - a, naval
        write(20,*) it, b - a
    end do
    close(20)

    ! ---- resultado: ponto medio do ultimo intervalo (mais uma avaliacao) ----
    eotimo = (a + b)/2.0d0
    cotimo = custo(eotimo)
    naval = naval + 1
    write(30,'(a,f12.8,a,f12.2)') 'e_min = ', eotimo, ' m | C(e_min) = R$ ', cotimo
    write(30,'(a,i4,a,i4)') 'iteracoes = ', it, ' | avaliacoes de C = ', naval
    ! intervalo ainda maior que a tolerancia: o laco parou pelo limite de iteracoes
    if (b - a > tol) then
        write(30,'(a)') 'ATENCAO: limite de iteracoes atingido (nao convergiu).'
    else
        write(30,'(a,es10.3)') 'convergiu: largura b - a = ', b - a
    end if
    close(30)

    write(*,'(a,f12.8,a,f12.2)') 'e_min = ', eotimo, ' m | C(e_min) = R$ ', cotimo
    write(*,'(a,i4,a,i4)') 'iteracoes = ', it, ' | avaliacoes de C = ', naval
    write(*,'(a)') 'Relatorio completo em outputs/resultados.txt'

contains
    ! q'(e): perda de calor por metro de tubo [W/m]
    real*8 function perda(e)
        real*8, intent(in) :: e
        real*8 :: r2, rcond, rconv
        r2 = r1 + e
        rcond = log(r2/r1)/(2.0d0*pi*kiso)
        rconv = 1.0d0/(2.0d0*pi*hconv*r2)
        perda = (ti - tinf)/(rcond + rconv)
    end function perda

    ! C(e) = C_E(e) + C_I(e) [R$]
    real*8 function custo(e)
        real*8, intent(in) :: e
        real*8 :: ce, cisol
        ce = pe*comp*perda(e)*tempo/1000.0d0
        cisol = ci*pi*comp*((r1 + e)**2 - r1**2)
        custo = ce + cisol
    end function custo
end program razao_aurea
