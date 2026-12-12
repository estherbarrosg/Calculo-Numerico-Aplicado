"""
metodos_sistemas.py

Método de Newton-Raphson para sistemas de duas equações não lineares com duas
incógnitas, F1(x1, x2) = 0 e F2(x1, x2) = 0.

A cada iteração o sistema não linear é linearizado em torno da aproximação
atual (série de Taylor de primeira ordem), o que dá um sistema linear 2x2 para
as correções:

    J * [dx1, dx2] = -[F1, F2]

em que J é a matriz Jacobiana. Esse sistema 2x2 é resolvido com a regra de
Cramer, sem resolvedores prontos de sistemas lineares (conforme o Manual de
Boas Práticas e o enunciado da atividade).

As funções são genéricas: servem para qualquer sistema 2x2 e não dependem do
problema das tubulações.

Funções para uso externo:
    resolver_cramer_2x2(...)           resolve um sistema linear 2x2
    newton_raphson_sistema_2x2(...)    Newton-Raphson para sistemas 2x2
"""


def resolver_cramer_2x2(a, b, c, d, r1, r2):
    """
    Resolve o sistema linear 2x2 pela regra de Cramer:

        a*x + b*y = r1
        c*x + d*y = r2

    Determinante principal:  D = a*d - b*c
    Soluções:                x = (r1*d - b*r2) / D
                             y = (a*r2 - r1*c) / D

    Entradas:
        a, b, c, d : elementos da matriz [[a, b], [c, d]]
        r1, r2     : termos independentes (lado direito)

    Saída:
        tupla (x, y), ou None se o determinante for zero (matriz singular,
        sistema sem solução única)
    """
    determinante = a * d - b * c

    # Determinante nulo: a divisão abaixo seria impossível
    if determinante == 0:
        return None

    x = (r1 * d - b * r2) / determinante
    y = (a * r2 - r1 * c) / determinante
    return x, y


def newton_raphson_sistema_2x2(funcoes, jacobiana, chute_x1, chute_x2,
                               tolerancia, max_iteracoes):
    """
    Método de Newton-Raphson para um sistema 2x2 de equações não lineares.

    A cada iteração:
        1. avalia os resíduos F1 e F2 e os quatro elementos da Jacobiana;
        2. resolve J * [dx1, dx2] = -[F1, F2] pela regra de Cramer;
        3. atualiza a solução: x1 = x1 + dx1 e x2 = x2 + dx2;
        4. testa o critério de parada max(|dx1|, |dx2|) < tolerancia.

    Entradas:
        funcoes       : função (x1, x2) -> (F1, F2) com os resíduos do sistema
        jacobiana     : função (x1, x2) -> (a, b, c, d) com os elementos da
                        matriz Jacobiana [[dF1/dx1, dF1/dx2], [dF2/dx1, dF2/dx2]]
        chute_x1      : estimativa inicial de x1
        chute_x2      : estimativa inicial de x2
        tolerancia    : o método para quando max(|dx1|, |dx2|) < tolerancia
        max_iteracoes : número máximo de iterações permitido

    Saídas (quatro valores):
        x1, x2    : última aproximação da solução
        historico : lista com uma tupla por iteração:
                    (k, x1, x2, F1, F2, dx1, dx2)
                    em que x1, x2, F1 e F2 são os valores no INÍCIO da
                    iteração e dx1, dx2 são as correções calculadas nela
        convergiu : True se o critério de parada foi atendido,
                    False se acabaram as iterações ou a Jacobiana ficou singular
    """
    historico = []
    x1 = chute_x1
    x2 = chute_x2

    # Cada volta resolve J * delta = -F pela regra de Cramer e atualiza (x1, x2)
    for iteracao in range(1, max_iteracoes + 1):
        # Resíduos e Jacobiana na aproximação atual
        f1, f2 = funcoes(x1, x2)
        a, b, c, d = jacobiana(x1, x2)

        # Sistema linear das correções: J * [dx1, dx2] = -[F1, F2]
        correcoes = resolver_cramer_2x2(a, b, c, d, -f1, -f2)

        # Jacobiana singular: não é possível calcular as correções
        if correcoes is None:
            return x1, x2, historico, False

        correcao_x1, correcao_x2 = correcoes

        historico.append((iteracao, x1, x2, f1, f2, correcao_x1, correcao_x2))

        # Atualiza a solução
        x1 = x1 + correcao_x1
        x2 = x2 + correcao_x2

        # Critério de parada: a maior correção, em valor absoluto, é pequena
        if max(abs(correcao_x1), abs(correcao_x2)) < tolerancia:
            return x1, x2, historico, True

    # Se o laço terminou sem atingir a tolerância, não houve convergência
    return x1, x2, historico, False
