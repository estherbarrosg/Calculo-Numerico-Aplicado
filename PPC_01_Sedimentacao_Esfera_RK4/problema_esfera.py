"""
problema_esfera.py

Física do PPC1: sedimentação de uma esfera em um fluido viscoso, em forma
ADIMENSIONAL. Este arquivo contém só as equações do problema e as soluções
analíticas usadas para validação. Nenhum método numérico aparece aqui.

Equação de movimento (enunciado, eq. 14), com arrasto de Stokes, correção de
Oseen e peso aparente (peso menos empuxo):

    m_p dv/dt = -6*pi*eta*a*v - (9/4)*pi*rho_f*a^2*v^2 + (4/3)*pi*a^3*delta_rho*g

Adimensionalização (feita na APC1):

    v* = v / Us        t* = t * Us / a

em que Us é a velocidade terminal de Stokes, definida por
    6*pi*eta*a*Us = (4/3)*pi*a^3*delta_rho*g.
Dividindo a equação por 6*pi*eta*a*Us, o peso aparente vira exatamente 1 e
sobram dois parâmetros adimensionais:

    St    = m_p*Us / (6*pi*eta*a^2)     número de Stokes
    Re_s  = rho_f*Us*a / eta            número de Reynolds de partícula

    St * dv*/dt* = 1 - v* - (3/8) * Re_s * v*^2          (eq. 9 do enunciado)

Com Re_s = 0 recai-se na equação de Stokes, St * dv*/dt* = 1 - v*.

Funções para uso externo:
    derivada_velocidade(...)         lado direito da EDO, f(t*, v*)
    velocidade_analitica_stokes(...) solução exata para Re_s = 0
    velocidade_terminal_oseen(...)   velocidade terminal v_inf (regime permanente)
    velocidade_analitica_oseen(...)  solução exata (Riccati) para Re_s diferente de 0
"""

import math  # exp e sqrt: funções matemáticas básicas

# Fração (3/8) que multiplica o termo de Oseen na equação adimensional (eq. 9)
COEFICIENTE_OSEEN = 3.0 / 8.0


def derivada_velocidade(tempo, velocidade, stokes, reynolds):
    """
    Lado direito da EDO adimensional: dv*/dt* = f(t*, v*).

        f(t*, v*) = (1 - v* - (3/8) * Re_s * v*^2) / St

    A equação é autônoma (não depende explicitamente de t*), mas o argumento
    `tempo` é mantido para que a função siga o formato geral f(t, y) esperado
    pelo método de Runge-Kutta.

    Entradas:
        tempo      : t*, tempo adimensional (não usado no cálculo)
        velocidade : v*, velocidade adimensional da esfera
        stokes     : St, número de Stokes (> 0)
        reynolds   : Re_s, número de Reynolds de partícula (>= 0)

    Saída:
        dv*/dt*, aceleração adimensional
    """
    arrasto_total = velocidade + COEFICIENTE_OSEEN * reynolds * velocidade ** 2
    return (1.0 - arrasto_total) / stokes


def velocidade_analitica_stokes(tempo, stokes):
    """
    Solução exata para Re_s = 0 e v*(0) = 0 (eq. 6 do enunciado):

        v*(t*) = 1 - exp(-t*/St)
    """
    return 1.0 - math.exp(-tempo / stokes)


def velocidade_terminal_oseen(reynolds):
    """
    Velocidade terminal adimensional v_inf: valor de v* em que dv*/dt* = 0, ou
    seja, raiz positiva de 1 - v - (3/8)*Re_s*v^2 = 0. Pela eq. (11):

        v_inf = (-1 + sqrt(1 + 1,5*Re_s)) / (0,75*Re_s)

    Esta forma tem cancelamento numérico quando Re_s é muito pequeno (subtrai
    números quase iguais) e divide por zero em Re_s = 0. Multiplicando e
    dividindo por (1 + sqrt(1 + 1,5*Re_s)) obtém-se a forma equivalente

        v_inf = 2 / (1 + sqrt(1 + 1,5*Re_s))

    que é estável e dá v_inf = 1 (Stokes) em Re_s = 0. É a usada aqui.
    """
    return 2.0 / (1.0 + math.sqrt(1.0 + 1.5 * reynolds))


def velocidade_analitica_oseen(tempo, stokes, reynolds):
    """
    Solução exata da equação de Riccati (eq. 9) com v*(0) = 0 (eqs. 10 e 11):

        v*(t*) = v_inf + 1 / ( Q/P + (-1/v_inf - Q/P) * exp(-P*t*) )

        Q = 3*Re_s / (8*St)
        P = -3*Re_s*v_inf / (4*St) - 1/St

    Dedução (conferida de forma independente): com u = v - v_inf, a EDO vira
    du/dt = P*u - Q*u^2 (equação de Bernoulli). Com w = 1/u fica linear,
    dw/dt = -P*w + Q, de solução w = Q/P + C*exp(-P*t). A condição
    u(0) = -v_inf dá C = -1/v_inf - Q/P.

    Em Re_s = 0 tem-se Q = 0 e a expressão recai em 1 - exp(-t/St).

    Entradas:
        tempo    : t*, tempo adimensional
        stokes   : St
        reynolds : Re_s (>= 0)

    Saída:
        v*(t*)
    """
    velocidade_terminal = velocidade_terminal_oseen(reynolds)
    q = 3.0 * reynolds / (8.0 * stokes)
    p = -3.0 * reynolds * velocidade_terminal / (4.0 * stokes) - 1.0 / stokes
    razao_q_p = q / p
    denominador = razao_q_p + (-1.0 / velocidade_terminal - razao_q_p) * math.exp(-p * tempo)
    return velocidade_terminal + 1.0 / denominador
