! =============================================================================
! rk4_resfriamento.f90 - Euler x Runge-Kutta de 4a ordem (resfriamento de Newton)
!
! EDO: dT/dt = -k (T - Tinf), T(0) = T0, com solucao exata
!      T(t) = Tinf + (T0 - Tinf) exp(-k t).
! O programa integra de t = 0 a t = 50 s com h = 10, 5, 2.5 e 1.25 s, compara
! os dois metodos com a exata e estima a ordem observada de cada um:
!      p = log2( erro(h) / erro(h/2) )   (Euler -> 1, RK4 -> 4).
!
! Compilar e executar (de dentro desta pasta):
!     gfortran -Wall rk4_resfriamento.f90 -o rk4_resfriamento
!     ./rk4_resfriamento           (Windows: .\rk4_resfriamento.exe)
! Saida: outputs/resultados.txt e outputs/curvas_h5.dat (t, Euler, RK4, exata)
! =============================================================================
program rk4_resfriamento
    implicit none
    real*8, parameter :: k = 0.04d0      ! constante de resfriamento [1/s]
    real*8, parameter :: tinf = 25.0d0   ! temperatura ambiente [C]
    real*8, parameter :: t0 = 105.0d0    ! temperatura inicial [C]
    real*8, parameter :: tf = 50.0d0     ! instante final [s]
    integer, parameter :: nh = 4         ! quantidade de passos testados
    real*8 :: hs(nh), erre(nh), errr(nh)
    real*8 :: h, te, tr, tex, t
    integer :: j, i, n

    open(30, file='outputs/resultados.txt', status='replace')
    write(30,'(a)') 'Euler x RK4 para dT/dt = -k (T - Tinf), k = 0.04 1/s, T0 = 105 C, Tinf = 25 C'
    write(30,'(a,f12.6,a)') 'T(50 s) exata = ', tinf + (t0 - tinf)*exp(-k*tf), ' C'
    write(30,'(a)') ''
    write(30,'(a8,a7,a14,a14,a14,a14)') 'h [s]', 'passos', 'T Euler', 'erro Euler', 'T RK4', 'erro RK4'

    do j = 1, nh                         ! um experimento para cada passo h
        h = 10.0d0/2.0d0**(j-1)          ! h = 10, 5, 2.5, 1.25 s
        hs(j) = h
        n = nint(tf/h)                   ! nint, e nao int: protege contra 9.999...
        te = t0                          ! condicoes iniciais FORA do laco no tempo
        tr = t0
        if (j == 2) then                 ! guarda as curvas so para h = 5 s
            open(20, file='outputs/curvas_h5.dat', status='replace')
            write(20,*) 0.0d0, te, tr, t0
        end if
        do i = 1, n                      ! marcha no tempo
            te = passo_euler(te, h)
            tr = passo_rk4(tr, h)
            t = i*h
            if (j == 2) write(20,*) t, te, tr, tinf + (t0 - tinf)*exp(-k*t)
        end do
        if (j == 2) close(20)
        tex = tinf + (t0 - tinf)*exp(-k*tf)
        erre(j) = te - tex
        errr(j) = tr - tex
        write(30,'(f8.3,i7,f14.6,es14.4,f14.6,es14.4)') h, n, te, erre(j), tr, errr(j)
    end do

    write(30,'(a)') ''
    write(30,'(a)') 'Ordem observada p = log2(erro(h)/erro(h/2)):'
    ! ordem observada a cada par de passos (h e h/2)
    do j = 1, nh-1
        write(30,'(a,f6.3,a,f6.3,a,f7.3,a,f7.3)') '  h = ', hs(j), ' -> ', hs(j+1), &
            ':  Euler p = ', log(erre(j)/erre(j+1))/log(2.0d0), &
            '   RK4 p = ', log(errr(j)/errr(j+1))/log(2.0d0)
    end do
    close(30)

    write(*,'(a,es12.4,a,es12.4)') 'h = 5 s: erro Euler = ', erre(2), ' | erro RK4 = ', errr(2)
    write(*,'(a)') 'Relatorio completo em outputs/resultados.txt'

contains
    ! lado direito da EDO
    real*8 function f(temp)
        real*8, intent(in) :: temp
        f = -k*(temp - tinf)
    end function f

    ! um passo de Euler: usa so a inclinacao do inicio do passo
    real*8 function passo_euler(y, dt)
        real*8, intent(in) :: y, dt
        passo_euler = y + dt*f(y)
    end function passo_euler

    ! um passo do RK4: quatro inclinacoes, TODAS a partir do mesmo y
    real*8 function passo_rk4(y, dt)
        real*8, intent(in) :: y, dt
        real*8 :: k1, k2, k3, k4
        k1 = f(y)
        k2 = f(y + dt/2.0d0*k1)
        k3 = f(y + dt/2.0d0*k2)
        k4 = f(y + dt*k3)
        passo_rk4 = y + dt/6.0d0*(k1 + 2.0d0*k2 + 2.0d0*k3 + k4)
    end function passo_rk4
end program rk4_resfriamento
