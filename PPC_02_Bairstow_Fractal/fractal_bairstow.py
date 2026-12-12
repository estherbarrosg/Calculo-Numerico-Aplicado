"""
fractal_bairstow.py

Varredura sistemática do plano de aproximações iniciais (r0, s0) do método de
Bairstow e classificação dos resultados (itens 6 e 7 do enunciado).

Para cada ponto (r0, s0) de uma malha, o método de Newton de
`encontrar_fator_quadratico` é executado UMA vez sobre o polinômio original,
isto é, mede-se a busca do primeiro fator quadrático. Registra-se se houve
convergência, em quantas iterações e para qual fator (r, s). Colorir o plano
pelo número de iterações dá o "fractal de Bairstow".

Funções para uso externo:
    varrer_plano(...)               malha de (r0, s0): iterações e fator encontrado
    classificar_fatores(...)        rótulo do fator de referência a que cada ponto converge
    estatisticas_do_mapa(...)       fração convergida, média, mediana e máximo de iterações
"""

from metodo_bairstow import encontrar_fator_quadratico


def varrer_plano(coeficientes, limite_r, limite_s, resolucao, tolerancia, max_iteracoes):
    """
    Percorre a malha resolucao x resolucao de aproximações iniciais.

    Entradas:
        coeficientes    : polinômio (ordem decrescente de grau, grau >= 3)
        limite_r        : (r_min, r_max) do eixo horizontal
        limite_s        : (s_min, s_max) do eixo vertical
        resolucao       : número de pontos por eixo
        tolerancia      : tolerância do critério de parada
        max_iteracoes   : limite de iterações por ponto

    Saídas:
        valores_r, valores_s : coordenadas da malha
        mapa_iteracoes       : mapa_iteracoes[i][j] é o número de iterações para
                               (r0, s0) = (valores_r[j], valores_s[i]); se não
                               convergiu, vale max_iteracoes + 1 (marca de falha)
        mapa_fatores         : mapa_fatores[i][j] é o par (r, s) encontrado, ou None
    """
    passo_r = (limite_r[1] - limite_r[0]) / (resolucao - 1)
    passo_s = (limite_s[1] - limite_s[0]) / (resolucao - 1)
    valores_r = [limite_r[0] + j * passo_r for j in range(resolucao)]
    valores_s = [limite_s[0] + i * passo_s for i in range(resolucao)]

    mapa_iteracoes = []
    mapa_fatores = []
    # Cada linha da imagem corresponde a um valor de s0
    for s0 in valores_s:
        linha_iteracoes = []
        linha_fatores = []
        # e cada coluna a um valor de r0: roda Bairstow a partir desse chute
        for r0 in valores_r:
            r, s, _, iteracoes, convergiu, _ = encontrar_fator_quadratico(
                coeficientes, r0, s0, tolerancia, max_iteracoes)
            # Convergiu: guarda o número de iterações e o fator (r, s) obtido; senão, marca como não convergido
            if convergiu:
                linha_iteracoes.append(iteracoes)
                linha_fatores.append((r, s))
            else:
                linha_iteracoes.append(max_iteracoes + 1)
                linha_fatores.append(None)
        mapa_iteracoes.append(linha_iteracoes)
        mapa_fatores.append(linha_fatores)
    return valores_r, valores_s, mapa_iteracoes, mapa_fatores


def classificar_fatores(mapa_fatores, fatores_referencia, distancia_maxima):
    """
    Para cada ponto da malha, diz a qual fator de referência o método convergiu.

    Entradas:
        mapa_fatores        : saída de varrer_plano
        fatores_referencia  : lista de pares (r, s) dos fatores exatos do polinômio
        distancia_maxima    : distância máxima (em r e s) para considerar que o par
                              encontrado "é" um fator de referência

    Saída:
        mapa_classes[i][j]: 0 se não convergiu (ou convergiu para um par que não
        está na lista); k se convergiu para fatores_referencia[k - 1].
    """
    mapa_classes = []
    # Percorre a imagem linha a linha
    for linha in mapa_fatores:
        linha_classes = []
        # e ponto a ponto, decidindo para qual fator o chute convergiu
        for fator in linha:
            classe = 0
            # Ponto sem convergência fica com a classe 0
            if fator is not None:
                # Compara o fator obtido com cada fator de referência
                for indice, (r_ref, s_ref) in enumerate(fatores_referencia):
                    # Fator dentro da distância máxima: o ponto recebe a cor desse fator
                    if abs(fator[0] - r_ref) <= distancia_maxima and abs(fator[1] - s_ref) <= distancia_maxima:
                        classe = indice + 1
                        break
            linha_classes.append(classe)
        mapa_classes.append(linha_classes)
    return mapa_classes


def estatisticas_do_mapa(mapa_iteracoes, max_iteracoes):
    """
    Resume a varredura.

    Saída (tupla):
        fracao_convergida  : fração de pontos que convergiram (0 a 1)
        media_iteracoes    : média de iterações entre os pontos que convergiram
        mediana_iteracoes  : mediana (idem)
        maximo_iteracoes   : maior número de iterações entre os que convergiram
    """
    iteracoes_convergidas = []
    total_de_pontos = 0
    # Percorre todos os pontos do mapa
    for linha in mapa_iteracoes:
        # contando o total
        for valor in linha:
            total_de_pontos += 1
            # e guardando o número de iterações dos que convergiram
            if valor <= max_iteracoes:
                iteracoes_convergidas.append(valor)
    iteracoes_convergidas.sort()
    quantidade = len(iteracoes_convergidas)
    # Nenhum ponto convergiu: não há estatística para calcular
    if quantidade == 0:
        return 0.0, float("nan"), float("nan"), 0
    mediana = iteracoes_convergidas[quantidade // 2] if quantidade % 2 == 1 else \
        0.5 * (iteracoes_convergidas[quantidade // 2 - 1] + iteracoes_convergidas[quantidade // 2])
    return (quantidade / total_de_pontos, sum(iteracoes_convergidas) / quantidade,
            mediana, iteracoes_convergidas[-1])
