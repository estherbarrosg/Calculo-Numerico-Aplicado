"""
metodo_muller.py

Método de Müller para encontrar raízes de funções.

O método usa três aproximações H0, H1, H2 para construir uma parábola que
interpola a função nesses pontos. Uma das interseções da parábola com o eixo
horizontal é a nova aproximação H3. Depois, os pontos são deslocados
(H0 <- H1, H1 <- H2, H2 <- H3) e o processo se repete.

Diferente da secante, que usa uma reta, a parábola pode cruzar o eixo em
valores complexos. Por isso o método usa números complexos (módulo cmath) e
pode encontrar raízes complexas, o que é útil em polinômios.

A função é genérica: serve para qualquer função f(x). Nada aqui depende do
problema do canal.

Função para uso externo:
    muller(...)
"""

import cmath  # raiz quadrada que aceita números negativos (resultado complexo)


def muller(funcao, x0, x1, x2, tolerancia, max_iteracoes):
    """
    Método de Müller.

    A cada iteração:
        1. h0 = x1 - x0 e h1 = x2 - x1;
        2. inclinações das duas secantes: d0 = (f1 - f0)/h0 e d1 = (f2 - f1)/h1;
        3. coeficientes da parábola: a = (d1 - d0)/(h1 + h0), b = a*h1 + d1, c = f2;
        4. discriminante D = sqrt(b^2 - 4*a*c);
        5. denominador E = b + D ou b - D, o de MAIOR módulo (evita cancelamento
           numérico);
        6. correção dx = -2*c / E e nova aproximação x3 = x2 + dx.

    Entradas:
        funcao        : função f(x) cuja raiz se procura (aceita x complexo)
        x0, x1, x2    : três aproximações iniciais
        tolerancia    : o método para quando |x3 - x2| < tolerancia
        max_iteracoes : número máximo de iterações permitido

    Saídas (três valores):
        raiz      : última aproximação (número complexo; parte imaginária
                    próxima de zero indica raiz real)
        historico : lista com uma tupla por iteração:
                    (k, x0, x1, x2, x3, f(x3), erro), com erro = |x3 - x2|
        convergiu : True se o critério de parada foi atendido,
                    False se acabaram as iterações ou houve divisão por zero
    """
    x0 = complex(x0)
    x1 = complex(x1)
    x2 = complex(x2)
    historico = []

    # Cada volta ajusta uma parábola pelos três últimos pontos e toma a raiz dela mais próxima de x2
    for iteracao in range(1, max_iteracoes + 1):
        # Valores da função nos três pontos atuais
        f0 = funcao(x0)
        f1 = funcao(x1)
        f2 = funcao(x2)

        # Passos entre os pontos
        passo0 = x1 - x0
        passo1 = x2 - x1

        # Pontos coincidentes: as divisões abaixo seriam impossíveis
        if passo0 == 0 or passo1 == 0 or passo0 + passo1 == 0:
            return x2, historico, False

        # Inclinações das secantes (diferenças divididas)
        inclinacao0 = (f1 - f0) / passo0
        inclinacao1 = (f2 - f1) / passo1

        # Coeficientes da parábola (b_muller evita confusão com outros "b")
        a = (inclinacao1 - inclinacao0) / (passo1 + passo0)
        b_muller = a * passo1 + inclinacao1
        c = f2

        # Discriminante: complexo quando a parábola não cruza o eixo real
        discriminante = cmath.sqrt(b_muller ** 2 - 4.0 * a * c)

        # Escolhe o denominador de maior módulo, para evitar o cancelamento
        # numérico entre b_muller e o discriminante
        if abs(b_muller + discriminante) > abs(b_muller - discriminante):
            denominador = b_muller + discriminante
        else:
            denominador = b_muller - discriminante

        # Denominador nulo: parábola sem interseção utilizável
        if denominador == 0:
            return x2, historico, False

        # Correção e nova aproximação
        correcao = -2.0 * c / denominador
        x3 = x2 + correcao

        f3 = funcao(x3)
        erro = abs(x3 - x2)

        historico.append((iteracao, x0, x1, x2, x3, f3, erro))

        # Critério de parada: o erro relativo aproximado ficou abaixo da tolerância
        if erro < tolerancia:
            return x3, historico, True

        # Desloca os pontos: o mais antigo (x0) é descartado
        x0 = x1
        x1 = x2
        x2 = x3

    # Se o laço terminou sem atingir a tolerância, não houve convergência
    return x2, historico, False
