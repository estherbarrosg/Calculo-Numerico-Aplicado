"""
metodos_otimizacao.py

Métodos de otimização UNIDIMENSIONAL sem derivadas, para minimizar uma função f(x) em um
intervalo. São genéricos: recebem a função como argumento e não sabem nada do problema físico.

1. razao_aurea: método intervalar. Mantém dois pontos internos que dividem o intervalo na
   razão áurea tau = (raiz(5) - 1)/2 = 0,618034..., o que permite reaproveitar um dos
   pontos (e o valor de f nele) a cada redução. Cada iteração custa UMA avaliação de f e
   encolhe o intervalo pelo fator tau.

2. interpolacao_quadratica: mantém três pontos x1 < x2 < x3 com f(x2) menor que f(x1) e
   f(x3) (o mínimo está "preso" entre x1 e x3). Ajusta a parábola p(x) = A x^2 + B x + D pelos
   três pontos, por diferenças divididas:

       d1 = (f2 - f1)/(x2 - x1),  A = ((f3 - f2)/(x3 - x2) - d1)/(x3 - x1),
       B = d1 - A (x1 + x2),      x_novo = -B / (2A)       (vértice da parábola)

   e usa o vértice como nova estimativa. Se f(x_novo) < f(x2) o vértice passa a ser o ponto
   central; senão ele só encurta o intervalo (quatro regras de atualização, abaixo).

   Proteções (a parábola pode não ser uma boa aproximação): se A <= 0 ou é numericamente
   muito pequeno, se o vértice cai fora de (x1, x3) ou praticamente coincide com x1 ou x3,
   faz-se, naquela iteração, um passo de razão áurea dentro do intervalo corrente.

   Critérios de parada: o principal é a largura x3 - x1 < tolerancia. Mas, com a parábola, o
   extremo x1 (ou x3) costuma ficar parado enquanto x2 já convergiu, e a largura estagna.
   Quando o vértice coincide com x2, a parábola está dizendo que x2 já é o mínimo; então o
   método para informando esse motivo (parar_pelo_vertice = True, o padrão) ou, no modo
   estrito (parar_pelo_vertice = False), segue com passos de razão áurea até a largura
   chegar à tolerância.

As funções contam as avaliações de f efetivamente realizadas (inclusive as dos pontos
iniciais e a do ponto final), pois em problemas reais cada avaliação pode ser cara.

Funções para uso externo:
    razao_aurea(funcao, limite_inferior, limite_superior, tolerancia, max_iteracoes)
    interpolacao_quadratica(funcao, x1, x2, x3, tolerancia, max_iteracoes, parar_pelo_vertice)
    coeficientes_da_parabola(x1, f1, x2, f2, x3, f3)   # usada também por graficos.py
"""

import math  # sqrt

razao_aurea_tau = (math.sqrt(5.0) - 1.0) / 2.0    # tau = 0,618034...
curvatura_minima_relativa = 1.0e-12               # abaixo disto, A é "numericamente muito pequeno"


def razao_aurea(funcao, limite_inferior, limite_superior, tolerancia, max_iteracoes):
    """
    Método da razão áurea (pseudocódigo do enunciado): reduz [a, b] até b - a <= tolerancia.

    Entradas:
        funcao          : f(x), a função a minimizar (deve ter um único mínimo em [a, b])
        limite_inferior : a
        limite_superior : b
        tolerancia      : largura final do intervalo, na unidade de x
        max_iteracoes   : limite de iterações

    Saída (dicionário):
        ponto_otimo (ponto médio do último intervalo), valor_otimo (f nesse ponto),
        iteracoes, avaliacoes (de f), convergiu, situacao (texto),
        historico: lista de (iteracao, a, b, avaliacoes até então); a iteração 0 é o início
    """
    # Verificações de entrada: intervalo válido
    if limite_inferior >= limite_superior:
        raise ValueError("É preciso ter limite_inferior < limite_superior.")
    # e tolerância e número de iterações coerentes
    if tolerancia <= 0.0 or max_iteracoes < 1:
        raise ValueError("A tolerância deve ser positiva e max_iteracoes >= 1.")

    avaliacoes = 0

    def avaliar(x):
        nonlocal avaliacoes
        avaliacoes += 1
        return funcao(x)

    a = limite_inferior
    b = limite_superior
    x1 = b - razao_aurea_tau * (b - a)
    x2 = a + razao_aurea_tau * (b - a)
    f1 = avaliar(x1)
    f2 = avaliar(x2)

    iteracao = 0
    historico = [(0, a, b, avaliacoes)]
    # Cada volta descarta a parte do intervalo que não contém o mínimo e reaproveita um dos pontos internos
    while abs(b - a) > tolerancia and iteracao < max_iteracoes:
        if f1 > f2:                      # o mínimo está em [x1, b]: descarta [a, x1]
            a = x1
            x1 = x2
            f1 = f2                      # reaproveita a avaliação anterior
            x2 = a + razao_aurea_tau * (b - a)
            f2 = avaliar(x2)
        else:                            # o mínimo está em [a, x2]: descarta [x2, b]
            b = x2
            x2 = x1
            f2 = f1                      # reaproveita a avaliação anterior
            x1 = b - razao_aurea_tau * (b - a)
            f1 = avaliar(x1)
        iteracao += 1
        historico.append((iteracao, a, b, avaliacoes))

    ponto_otimo = (a + b) / 2.0
    valor_otimo = avaliar(ponto_otimo)
    convergiu = abs(b - a) <= tolerancia
    situacao = (f"convergiu: largura b - a = {b - a:.2e} <= {tolerancia:g}" if convergiu
                else f"NÃO convergiu: limite de {max_iteracoes} iterações")
    return {"ponto_otimo": ponto_otimo, "valor_otimo": valor_otimo, "iteracoes": iteracao,
            "avaliacoes": avaliacoes, "convergiu": convergiu, "situacao": situacao,
            "historico": historico}


def passo_de_razao_aurea(x1, x2, x3):
    """
    Novo ponto de teste dentro de (x1, x3) quando a parábola não é confiável: na maior das
    duas partes, a uma fração 1 - tau = 0,381966 de distância de x2. Sempre cai
    estritamente dentro do intervalo e distinto de x1, x2 e x3.
    """
    # Coloca o novo ponto no maior dos dois subintervalos, (x2, x3) ou (x1, x2)
    if x3 - x2 >= x2 - x1:
        return x2 + (1.0 - razao_aurea_tau) * (x3 - x2)
    return x2 - (1.0 - razao_aurea_tau) * (x2 - x1)


def coeficientes_da_parabola(x1, f1, x2, f2, x3, f3):
    """
    Parábola p(x) = f1 + d1 (x - x1) + A (x - x1)(x - x2) que passa pelos três pontos
    (diferenças divididas de Newton). Devolve (d1, A, B), com B = d1 - A (x1 + x2); na forma
    expandida p(x) = A x^2 + B x + constante, de modo que o vértice é x = -B / (2 A).
    """
    d1 = (f2 - f1) / (x2 - x1)
    a_parabola = ((f3 - f2) / (x3 - x2) - d1) / (x3 - x1)
    b_parabola = d1 - a_parabola * (x1 + x2)
    return d1, a_parabola, b_parabola


def interpolacao_quadratica(funcao, x1, x2, x3, tolerancia, max_iteracoes, parar_pelo_vertice=True):
    """
    Interpolação quadrática com três pontos e proteções.

    Entradas:
        funcao              : f(x), a função a minimizar
        x1, x2, x3          : tripla inicial, x1 < x2 < x3, com f(x2) < f(x1) e f(x2) < f(x3)
        tolerancia          : critério principal: largura x3 - x1 < tolerancia. Também é a
                              distância abaixo da qual o vértice "coincide" com um ponto
        max_iteracoes       : limite de iterações
        parar_pelo_vertice  : True: para quando o vértice coincide com x2 (informando o motivo);
                              False: modo estrito, só para pela largura

    Saída (dicionário):
        ponto_otimo (x2 final), valor_otimo, iteracoes, avaliacoes, convergiu, situacao,
        protecoes: lista de (iteracao, motivo) dos passos de razão áurea,
        historico: lista de dicionários, um por iteração, com x_novo, f_novo, tipo_de_passo,
                   x1, x2, x3 (a tripla DEPOIS da atualização), largura (x3 - x1 depois da
                   atualização), variacao_x2 (|x2 depois - x2 antes|) e avaliacoes até então
    Lança ValueError se a tripla inicial não prende um mínimo.
    """
    # Verificações de entrada: tolerância e número de iterações coerentes
    if tolerancia <= 0.0 or max_iteracoes < 1:
        raise ValueError("A tolerância deve ser positiva e max_iteracoes >= 1.")
    # e pontos em ordem crescente
    if not x1 < x2 < x3:
        raise ValueError("É preciso ter x1 < x2 < x3.")

    avaliacoes = 0

    def avaliar(x):
        nonlocal avaliacoes
        avaliacoes += 1
        return funcao(x)

    f1 = avaliar(x1)
    f2 = avaliar(x2)
    f3 = avaliar(x3)
    # A tripla só "prende" um mínimo se o ponto do meio tiver o menor custo
    if not (f2 < f1 and f2 < f3):
        raise ValueError(f"Tripla inicial inválida: é preciso f(x2) < f(x1) e f(x2) < f(x3), "
                         f"mas f1 = {f1:.4f}, f2 = {f2:.4f}, f3 = {f3:.4f}.")

    historico = []
    protecoes = []
    iteracao = 0
    convergiu = False
    situacao = None

    # Cada volta ajusta uma parábola pelos três pontos e troca um deles pelo vértice dela
    while True:
        # Parada pela largura: os três pontos estão mais próximos que a tolerância
        if x3 - x1 < tolerancia:
            convergiu = True
            situacao = f"convergiu: largura x3 - x1 = {x3 - x1:.2e} < {tolerancia:g}"
            break
        # Parada pelo limite de iterações
        if iteracao >= max_iteracoes:
            situacao = f"NÃO convergiu: limite de {max_iteracoes} iterações"
            break

        # Parábola por diferenças divididas (só A e B são usados para achar o vértice)
        _, a_parabola, b_parabola = coeficientes_da_parabola(x1, f1, x2, f2, x3, f3)
        curvatura_minima = curvatura_minima_relativa * max(abs(f1), abs(f2), abs(f3)) / (x3 - x1) ** 2

        motivo = None
        # Parábola com concavidade para baixo (ou quase reta): o vértice não serve
        if a_parabola <= curvatura_minima:
            motivo = "A <= 0 ou numericamente muito pequeno (parábola sem mínimo útil)"
        else:
            x_novo = -b_parabola / (2.0 * a_parabola)
            # Vértice fora do intervalo atual: não pode ser usado
            if not x1 < x_novo < x3:
                motivo = "vértice fora de (x1, x3)"
            # Vértice coincide com x2: no modo "vértice" isso encerra; no modo estrito, troca por razão áurea
            elif abs(x_novo - x2) < tolerancia:
                # Modo "vértice": parar quando o novo ponto repete x2
                if parar_pelo_vertice:
                    convergiu = True
                    situacao = (f"convergiu: o vértice da parábola coincide com x2 "
                                f"(|x_novo - x2| = {abs(x_novo - x2):.2e} < {tolerancia:g}); "
                                f"largura final x3 - x1 = {x3 - x1:.2e}")
                    break
                motivo = "vértice coincide com x2 (modo estrito: só a largura encerra)"
            # Vértice colado em x1 ou x3: o passo quase não reduziria o intervalo
            elif abs(x_novo - x1) < tolerancia or abs(x_novo - x3) < tolerancia:
                motivo = "vértice praticamente coincide com x1 ou x3"

        # Algum problema com o vértice: usa um passo de razão áurea no lugar
        if motivo is not None:
            x_novo = passo_de_razao_aurea(x1, x2, x3)
            tipo_de_passo = "razão áurea"
            protecoes.append((iteracao + 1, motivo))
        else:
            tipo_de_passo = "parábola"

        f_novo = avaliar(x_novo)
        x2_antes = x2

        # As quatro regras de atualização do enunciado
        if x_novo < x2 and f_novo < f2:
            x1, x2, x3, f1, f2, f3 = x1, x_novo, x2, f1, f_novo, f2
        elif x_novo < x2:                               # f_novo >= f2
            x1, x2, x3, f1, f2, f3 = x_novo, x2, x3, f_novo, f2, f3
        elif f_novo < f2:                               # x_novo > x2
            x1, x2, x3, f1, f2, f3 = x2, x_novo, x3, f2, f_novo, f3
        else:                                           # x_novo > x2 e f_novo >= f2
            x1, x2, x3, f1, f2, f3 = x1, x2, x_novo, f1, f2, f_novo

        iteracao += 1
        historico.append({"iteracao": iteracao, "x_novo": x_novo, "f_novo": f_novo,
                          "tipo_de_passo": tipo_de_passo, "largura": x3 - x1,
                          "x1": x1, "x2": x2, "x3": x3, "variacao_x2": abs(x2 - x2_antes),
                          "avaliacoes": avaliacoes})

    return {"ponto_otimo": x2, "valor_otimo": f2, "iteracoes": iteracao, "avaliacoes": avaliacoes,
            "convergiu": convergiu, "situacao": situacao, "protecoes": protecoes,
            "historico": historico}
