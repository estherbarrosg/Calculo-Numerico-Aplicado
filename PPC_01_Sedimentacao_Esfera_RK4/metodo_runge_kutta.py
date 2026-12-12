"""
metodo_runge_kutta.py

Método de Runge-Kutta clássico de quarta ordem (RK4) para uma EDO escalar de
valor inicial

    dy/dt = f(t, y),   y(t0) = y0.

Em cada passo de tamanho h:

    k1 = f(t,       y)
    k2 = f(t + h/2, y + h*k1/2)
    k3 = f(t + h/2, y + h*k2/2)
    k4 = f(t + h,   y + h*k3)
    y_{i+1} = y_i + (h/6) * (k1 + 2*k2 + 2*k3 + k4)

O erro local é O(h^5) e o erro global é O(h^4). Na implementação, nenhuma
biblioteca de integração é usada: só aritmética básica.

A função é genérica: serve para qualquer f(t, y). Nada aqui depende do
problema da esfera.

Funções para uso externo:
    passo_rk4(...)     avança um passo
    integrar_rk4(...)  integra de t0 a tf com passo fixo e guarda o histórico
"""


def passo_rk4(funcao, tempo, valor, passo):
    """
    Avança a solução um passo h com RK4.

    Entradas:
        funcao : função f(t, y) que devolve dy/dt
        tempo  : instante atual t_i
        valor  : y_i, solução no instante atual
        passo  : h, tamanho do passo de tempo

    Saída:
        y_{i+1}, solução em t_i + h
    """
    k1 = funcao(tempo, valor)
    k2 = funcao(tempo + 0.5 * passo, valor + 0.5 * passo * k1)
    k3 = funcao(tempo + 0.5 * passo, valor + 0.5 * passo * k2)
    k4 = funcao(tempo + passo, valor + passo * k3)
    return valor + passo * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0


def integrar_rk4(funcao, valor_inicial, tempo_inicial, tempo_final, passo):
    """
    Integra dy/dt = f(t, y) de tempo_inicial até tempo_final com passo fixo.

    O número de passos é n = (tf - t0)/h arredondado, e o instante do passo i é
    sempre t0 + i*h. Calcular o tempo assim (e não somando h repetidamente)
    evita o acúmulo de erro de arredondamento ao longo de muitos passos.

    Entradas:
        funcao        : função f(t, y)
        valor_inicial : y0, condição inicial
        tempo_inicial : t0
        tempo_final   : tf (> t0)
        passo         : h (> 0); precisa dividir (tf - t0) um número inteiro de vezes

    Saídas:
        lista_tempos  : [t0, t1, ..., tn]
        lista_valores : [y0, y1, ..., yn]

    Lança ValueError se o passo não dividir o intervalo de forma exata. "raise"
    interrompe o programa com uma mensagem de erro clara, em vez de integrar
    até um tempo final diferente do pedido sem avisar.
    """
    numero_de_passos = round((tempo_final - tempo_inicial) / passo)
    # O passo precisa dividir o intervalo em um número inteiro de passos
    if numero_de_passos < 1 or abs(numero_de_passos * passo - (tempo_final - tempo_inicial)) > 1e-9:
        raise ValueError(
            f"O passo h = {passo} não divide o intervalo [{tempo_inicial}, {tempo_final}] "
            "um número inteiro de vezes.")

    lista_tempos = [tempo_inicial]
    lista_valores = [valor_inicial]
    valor_atual = valor_inicial
    # Avança um passo de RK4 por volta, guardando cada ponto da trajetória
    for i in range(numero_de_passos):
        tempo_atual = tempo_inicial + i * passo
        valor_atual = passo_rk4(funcao, tempo_atual, valor_atual, passo)
        lista_tempos.append(tempo_inicial + (i + 1) * passo)
        lista_valores.append(valor_atual)
    return lista_tempos, lista_valores
