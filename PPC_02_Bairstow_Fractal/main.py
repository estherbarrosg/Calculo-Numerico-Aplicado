"""
main.py

PPC2 - Método de Bairstow para raízes de polinômios e fractal de Bairstow.

O que este script faz (os números são os itens do enunciado do PPC):
    0. Confere o polinômio característico da APC2, expandindo
       det(lambda^2 M + lambda C + K) a partir dos parâmetros físicos;
    1. Valida o método em polinômios de graus 1 a 7 com raízes conhecidas,
       incluindo raízes complexas conjugadas (itens 1 e 2);
    2. Estuda a convergência para diferentes (r0, s0), com a convergência de
       Newton passo a passo e uma tabela de aproximações iniciais (item 3);
    3. Calcula os autovalores do sistema da APC2 e os interpreta fisicamente:
       estabilidade, amortecimento e frequência (itens 4 e 5);
    4. Varre o plano (r0, s0) e resume a convergência (itens 6 e 7; as figuras
       do fractal são feitas por graficos.py);
    5. Imprime tudo no console e salva o relatório em outputs/resultados.txt.

O sistema físico está em problema_vibracao.py, o método em metodo_bairstow.py
e a varredura em fractal_bairstow.py.

Como executar (dentro da pasta PPC_02_Bairstow_Fractal):
    python main.py
"""

import math   # sqrt, atan2 e pi, para interpretar os autovalores
import os     # só para montar o caminho da pasta outputs

from metodo_bairstow import bairstow, encontrar_fator_quadratico, raizes_do_fator
from polinomios import avaliar_polinomio, polinomio_a_partir_das_raizes
from problema_vibracao import (
    massas, amortecimentos, rigidezes, coeficientes_apc2, raizes_validacao_7a_ordem,
    matrizes_do_sistema, polinomio_caracteristico, razao_modal,
)
from fractal_bairstow import varrer_plano, classificar_fatores, estatisticas_do_mapa

# ---------------------------------------------------------------------------
# Configuração (dados de entrada da atividade)
# ---------------------------------------------------------------------------
chute_padrao = (1.0, 1.0)         # (r0, s0) das análises principais
tolerancia = 1e-10                # critério de parada: |dr| <= tol*max(1,|r|), idem para s
max_iteracoes = 100               # limite de iterações por fator

# Polinômios de teste com raízes conhecidas (graus 1 a 7). Os complexos vêm em pares conjugados.
polinomios_de_teste = [
    ("grau 1", [2.0 + 0j]),
    ("grau 2 (par complexo)", [1 + 2j, 1 - 2j]),
    ("grau 3", [1.0 + 0j, -1 + 2j, -1 - 2j]),
    ("grau 4 (reais)", [-1.0 + 0j, -2.0 + 0j, 3.0 + 0j, 0.5 + 0j]),
    ("grau 5 (com raiz nula)", [0.0 + 0j, 1.0 + 0j, -2.0 + 0j, 1 + 1j, 1 - 1j]),
    ("grau 6 (dois pares complexos)", [-1 + 1j, -1 - 1j, 2 + 3j, 2 - 3j, 1.0 + 0j, -4.0 + 0j]),
    ("grau 7 (enunciado)", [complex(raiz) for raiz in raizes_validacao_7a_ordem]),
]

# Item 3: aproximações iniciais comparadas no polinômio da APC2
chutes_convergencia = [(1.0, 1.0), (0.0, 0.0), (-1.0, -1.0), (3.0, 3.0), (-3.0, 3.0),
                       (3.0, -3.0), (-3.0, -3.0), (0.0, -3.0), (-0.5, -3.5),
                       (-4.0, -20.0), (-4.3, -21.5), (-6.0, -25.0), (-8.0, -30.0)]
chute_historico = (1.0, 1.0)      # (r0, s0) cujo histórico de Newton é impresso
resolucao_grade_7a_ordem = 41     # malha (r0, s0) do teste de robustez no polinômio de 7a ordem
tolerancia_raiz_7a_ordem = 1e-6   # erro aceito para considerar a raiz "recuperada" nessa malha

# Itens 6 e 7: fractal
limite_plano = (-3.0, 3.0)        # eixos r0 e s0 (como na figura do enunciado)
resolucao_fractal = 200           # pontos por eixo
tolerancia_fractal = 1e-8
max_iteracoes_fractal = 50
distancia_classificacao = 1e-4    # |r - r_ref| e |s - s_ref| máximos para atribuir o fator
janela_ampla_r = (-10.0, 5.0)     # janela maior, que inclui a região do segundo fator (r = -4,3; s = -21,5)
janela_ampla_s = (-30.0, 10.0)


def formatar_raiz(raiz, tolerancia_parte_imaginaria=1e-9):
    """Texto de uma raiz: só a parte real se a imaginária for desprezível."""
    # Parte imaginária desprezível: mostra a raiz como número real
    if abs(raiz.imag) <= tolerancia_parte_imaginaria:
        return f"{raiz.real:+.6f}"
    sinal = "+" if raiz.imag >= 0 else "-"
    return f"{raiz.real:+.6f} {sinal} {abs(raiz.imag):.6f}i"


def erro_maximo_das_raizes(raizes_calculadas, raizes_exatas):
    """
    Compara os dois conjuntos de raízes sem depender da ordem: cada raiz exata é
    pareada com a raiz calculada mais próxima ainda não usada. Devolve o maior |erro|.
    """
    disponiveis = list(raizes_calculadas)
    maior_erro = 0.0
    # Para cada raiz exata, procura a raiz calculada mais próxima e mede a diferença
    for raiz_exata in raizes_exatas:
        melhor = min(disponiveis, key=lambda candidata: abs(candidata - raiz_exata))
        maior_erro = max(maior_erro, abs(melhor - raiz_exata))
        disponiveis.remove(melhor)
    return maior_erro


def ordenar_raizes(raizes):
    """Ordem de impressão: por parte real e depois por parte imaginária."""
    return sorted(raizes, key=lambda raiz: (round(raiz.real, 9), round(raiz.imag, 9)))


# ---------------------------------------------------------------------------
# Análises. Cada uma devolve linhas de texto para o relatório.
# ---------------------------------------------------------------------------
def analise_polinomio_da_apc2():
    """Item 0: confere o polinômio característico a partir de M, C e K."""
    massa, amortecimento, rigidez = matrizes_do_sistema(massas, amortecimentos, rigidezes)
    obtido = polinomio_caracteristico(massa, amortecimento, rigidez)
    diferenca = max(abs(a - b) for a, b in zip(obtido, coeficientes_apc2))
    return ["", "=" * 78, "POLINÔMIO CARACTERÍSTICO DO SISTEMA (APC2)", "=" * 78,
            f"M = {massa}", f"C = {amortecimento}", f"K = {rigidez}",
            f"det(lambda^2 M + lambda C + K) expandido pelo programa: {obtido}",
            f"Polinômio obtido à mão na APC2 (P = l^4 + 5 l^3 + 28 l^2 + 30 l + 75): {coeficientes_apc2}",
            f"Diferença máxima entre os coeficientes: {diferenca:.1e}"]


def analise_validacao():
    """Itens 1 e 2: raízes conhecidas, graus 1 a 7."""
    linhas = ["", "=" * 78,
              f"ITENS 1 e 2 - Validação com raízes conhecidas (r0, s0) = {chute_padrao}, tol = {tolerancia:g}",
              "=" * 78,
              f"{'polinômio':<32} | {'convergiu':>9} | {'fatores':>7} | {'erro máx nas raízes':>20}",
              "-" * 78]
    # Testa Bairstow em polinômios de grau 1 a 7 com raízes conhecidas
    for nome, raizes_exatas in polinomios_de_teste:
        coeficientes = polinomio_a_partir_das_raizes(raizes_exatas)
        raizes, fatores, convergiu = bairstow(coeficientes, *chute_padrao, tolerancia, max_iteracoes)
        erro = erro_maximo_das_raizes(raizes, raizes_exatas) if convergiu else float("nan")
        linhas.append(f"{nome:<32} | {'sim' if convergiu else 'NÃO':>9} | {len(fatores):>7} | {erro:>20.3e}")

    coeficientes_7 = polinomio_a_partir_das_raizes(raizes_validacao_7a_ordem)
    raizes_7, fatores_7, _ = bairstow(coeficientes_7, *chute_padrao, tolerancia, max_iteracoes)
    linhas += ["", "Polinômio de 7a ordem do enunciado, construído multiplicando os monômios (x - raiz):",
               f"  coeficientes (ordem decrescente) = {coeficientes_7}",
               "  fatores x^2 - r x - s extraídos, na ordem (r, s, iterações) e as raízes que cada um dá:"]
    # Mostra cada fator quadrático do polinômio de 7a ordem e as raízes dele
    for r, s, iteracoes in fatores_7:
        linhas.append(f"    ({r:.6f}, {s:.6f}, {iteracoes} it.)  ->  " +
                      ", ".join(formatar_raiz(raiz) for raiz in ordenar_raizes(raizes_do_fator(r, s))))
    linhas.append("  raízes encontradas (ordem crescente): " +
                  ", ".join(formatar_raiz(raiz) for raiz in ordenar_raizes(raizes_7)))
    linhas.append(f"  raízes esperadas: {[int(raiz) for raiz in sorted(raizes_validacao_7a_ordem)]}")
    return linhas


def analise_convergencia():
    """Item 3: convergência de Newton e influência de (r0, s0) no polinômio da APC2."""
    linhas = ["", "=" * 78, "ITEM 3 - Convergência e influência de (r0, s0) (polinômio da APC2)", "=" * 78,
              f"Histórico do primeiro fator para (r0, s0) = {chute_historico}: erro e_k = max(|r_k - r*|, |s_k - s*|)",
              f"{'k':>3} | {'r_k':>14} | {'s_k':>14} | {'e_k':>11} | {'dígitos corretos':>16}", "-" * 68]
    r_final, s_final, _, _, _, historico = encontrar_fator_quadratico(
        coeficientes_apc2, *chute_historico, tolerancia, max_iteracoes)
    erros = [max(abs(r - r_final), abs(s - s_final)) for _, r, s, _, _ in historico]
    # Uma linha por iteração, com o erro e o número de dígitos corretos
    for indice, (iteracao, r, s, _, _) in enumerate(historico):
        # Na convergência quadrática o erro é elevado ao quadrado a cada iteração,
        # então o número de dígitos corretos, -log10(e_k), dobra. Erros abaixo de
        # 1e-15 já estão no nível do arredondamento e não têm dígitos a contar.
        digitos = f"{max(0.0, -math.log10(erros[indice])):>16.1f}" if erros[indice] > 1e-15 else f"{'(arredondamento)':>16}"
        linhas.append(f"{iteracao:>3} | {r:>14.8f} | {s:>14.8f} | {erros[indice]:>11.3e} | {digitos}")

    linhas += ["", "Primeiro fator para diferentes aproximações iniciais:",
               f"{'(r0, s0)':>14} | {'iterações':>9} | {'(r, s) encontrado':>26} | {'raízes do fator':<38} | todas as raízes?",
               "-" * 105]
    # Testa vários chutes iniciais no polinômio da APC2
    for r0, s0 in chutes_convergencia:
        r, s, _, iteracoes, convergiu, _ = encontrar_fator_quadratico(
            coeficientes_apc2, r0, s0, tolerancia, max_iteracoes)
        _, fatores_totais, todas = bairstow(coeficientes_apc2, r0, s0, tolerancia, max_iteracoes)
        # Convergiu: mostra as raízes do fator; senão, registra a falha
        if convergiu:
            texto_das_raizes = ", ".join(formatar_raiz(x) for x in ordenar_raizes(raizes_do_fator(r, s)))
            linhas.append(f"{str((r0, s0)):>14} | {iteracoes:>9} | {f'({r:.5f}, {s:.5f})':>26} | "
                          f"{texto_das_raizes:<38} | {'sim (' + str(sum(f[2] for f in fatores_totais)) + ' it.)' if todas else 'NÃO'}")
        else:
            linhas.append(f"{str((r0, s0)):>14} | {iteracoes:>9} | {'não convergiu':>26} | {'-':<38} | NÃO")
    return linhas


def analise_sistema_fisico():
    """Itens 4 e 5: autovalores do sistema da APC2 e interpretação física."""
    massa, amortecimento, rigidez = matrizes_do_sistema(massas, amortecimentos, rigidezes)
    raizes, fatores, convergiu = bairstow(coeficientes_apc2, *chute_padrao, tolerancia, max_iteracoes)
    raizes = ordenar_raizes(raizes)
    soma = sum(raizes)
    produto = 1.0
    # Produto de todas as raízes, para conferir com a relação de Vieta
    for raiz in raizes:
        produto *= raiz
    grau = len(coeficientes_apc2) - 1

    linhas = ["", "=" * 78,
              f"ITENS 4 e 5 - Autovalores do sistema da APC2, (r0, s0) = {chute_padrao}", "=" * 78,
              f"Convergiu: {'sim' if convergiu else 'NÃO'}; iterações por fator: {[f[2] for f in fatores]}",
              f"{'n':>3} {'lambda':>28} | {'|P(lambda)|':>12}", "-" * 46]
    # Mostra cada raiz e o resíduo |P(lambda)|, que deve ser praticamente zero
    for indice, raiz in enumerate(raizes, start=1):
        linhas.append(f"{indice:>3} {formatar_raiz(raiz):>28} | {abs(avaliar_polinomio(coeficientes_apc2, raiz)):>12.2e}")
    linhas += ["",
               f"Soma das raízes = {soma.real:.10f} (Vieta: -a3/a4 = {-coeficientes_apc2[1] / coeficientes_apc2[0]:.10f})",
               f"Produto das raízes = {produto.real:.10f} (Vieta: (-1)^n a0/a4 = "
               f"{(-1) ** grau * coeficientes_apc2[-1] / coeficientes_apc2[0]:.10f})",
               "", "Interpretação física de cada par lambda = alpha +- beta i:",
               f"{'modo':>5} | {'alpha':>9} | {'beta':>8} | {'|lambda|':>8} | {'zeta':>7} | {'tau=1/|alpha|':>13} | "
               f"{'T=2pi/beta':>10} | {'|phi2/phi1|':>11} | {'fase [graus]':>12}",
               "-" * 105]
    # cada par conjugado aparece uma vez: usa-se o autovalor com beta > 0
    pares = [raiz for raiz in raizes if raiz.imag > 0.0]
    # Interpretação física de cada modo: amortecimento, frequência, período e forma modal
    for numero_do_modo, raiz in enumerate(sorted(pares, key=lambda x: abs(x)), start=1):
        modulo = abs(raiz)
        razao = razao_modal(raiz, massa, amortecimento, rigidez)
        linhas.append(f"{numero_do_modo:>5} | {raiz.real:>9.4f} | {raiz.imag:>8.4f} | {modulo:>8.4f} | "
                      f"{-raiz.real / modulo:>7.4f} | {1.0 / abs(raiz.real):>13.4f} | "
                      f"{2.0 * math.pi / raiz.imag:>10.4f} | {abs(razao):>11.4f} | "
                      f"{math.degrees(math.atan2(razao.imag, razao.real)):>12.2f}")
    linhas.append("  zeta = -alpha/|lambda| é a razão de amortecimento; |lambda| é a frequência natural não amortecida.")
    linhas += ["", "Cada par conjugado é um fator x^2 - r x - s com r = 2 alpha e s = -|lambda|^2 (relações de Vieta):"]
    # Fator quadrático (r, s) correspondente a cada par conjugado
    for numero_do_modo, raiz in enumerate(sorted(pares, key=lambda x: abs(x)), start=1):
        linhas.append(f"  modo {numero_do_modo}: r = 2 alpha = {2.0 * raiz.real:.6f},  s = -|lambda|^2 = {-abs(raiz) ** 2:.6f}")
    return linhas


def analise_robustez_7a_ordem():
    """Item 3 (complemento): em quantas aproximações iniciais o polinômio de 7a ordem é resolvido por completo?"""
    coeficientes_7 = polinomio_a_partir_das_raizes(raizes_validacao_7a_ordem)
    passo = (limite_plano[1] - limite_plano[0]) / (resolucao_grade_7a_ordem - 1)
    total = 0
    recuperados = 0
    # Varre uma malha de chutes (r0, s0): linhas i variam s0
    for i in range(resolucao_grade_7a_ordem):
        # e colunas j variam r0
        for j in range(resolucao_grade_7a_ordem):
            r0 = limite_plano[0] + j * passo
            s0 = limite_plano[0] + i * passo
            total += 1
            raizes, _, convergiu = bairstow(coeficientes_7, r0, s0, tolerancia, max_iteracoes)
            # Conta o chute como recuperado se todas as raízes conferem com as exatas
            if convergiu and erro_maximo_das_raizes(raizes, raizes_validacao_7a_ordem) <= tolerancia_raiz_7a_ordem:
                recuperados += 1
    return ["", f"Robustez no polinômio de 7a ordem: malha {resolucao_grade_7a_ordem} x {resolucao_grade_7a_ordem} de (r0, s0) em "
                f"[{limite_plano[0]:g}, {limite_plano[1]:g}]^2,",
            f"  as 7 raízes foram recuperadas (erro <= {tolerancia_raiz_7a_ordem:g}) em {recuperados} de {total} pontos "
            f"({100.0 * recuperados / total:.1f}%)."]


def calcular_mapas():
    """
    Varre o plano (r0, s0) em três casos: polinômio da APC2 e o de 7a ordem na janela do
    enunciado, e polinômio da APC2 em uma janela maior. Devolve, de cada caso,
    (valores_r, valores_s, mapa_iteracoes, mapa_fatores).
    """
    mapa_apc2 = varrer_plano(coeficientes_apc2, limite_plano, limite_plano, resolucao_fractal,
                             tolerancia_fractal, max_iteracoes_fractal)
    coeficientes_7 = polinomio_a_partir_das_raizes(raizes_validacao_7a_ordem)
    mapa_7a_ordem = varrer_plano(coeficientes_7, limite_plano, limite_plano, resolucao_fractal,
                                 tolerancia_fractal, max_iteracoes_fractal)
    mapa_ampla = varrer_plano(coeficientes_apc2, janela_ampla_r, janela_ampla_s, resolucao_fractal,
                              tolerancia_fractal, max_iteracoes_fractal)
    return mapa_apc2, mapa_7a_ordem, mapa_ampla


def fatores_de_referencia_apc2():
    """Os dois fatores quadráticos reais exatos do polinômio da APC2 (do passo de validação)."""
    _, fatores, _ = bairstow(coeficientes_apc2, *chute_padrao, tolerancia, max_iteracoes)
    return [(r, s) for r, s, _ in fatores]


def analise_fractal(mapa_apc2, mapa_7a_ordem, mapa_ampla):
    """Itens 6 e 7: estatísticas da varredura do plano (r0, s0)."""
    referencia = fatores_de_referencia_apc2()
    total = resolucao_fractal ** 2

    linhas = ["", "=" * 78,
              f"ITENS 6 e 7 - Varredura do plano (r0, s0) em [{limite_plano[0]:g}, {limite_plano[1]:g}]^2, "
              f"{resolucao_fractal} x {resolucao_fractal} pontos", "=" * 78,
              f"(tol = {tolerancia_fractal:g}, máximo de {max_iteracoes_fractal} iterações; mede-se só o primeiro fator)",
              f"{'polinômio':<22} | {'convergiram':>11} | {'média it.':>9} | {'mediana':>7} | {'máximo':>6}", "-" * 66]
    # Estatísticas de convergência de cada mapa do fractal
    for nome, mapa in [("APC2 (grau 4)", mapa_apc2), ("7a ordem (enunciado)", mapa_7a_ordem)]:
        fracao, media, mediana, maximo = estatisticas_do_mapa(mapa[2], max_iteracoes_fractal)
        linhas.append(f"{nome:<22} | {100.0 * fracao:>10.2f}% | {media:>9.2f} | {mediana:>7.1f} | {maximo:>6}")

    # Lista os fatores que aparecem em cada janela do plano (r0, s0)
    for titulo, mapa in [(f"APC2, janela do enunciado [{limite_plano[0]:g}, {limite_plano[1]:g}]^2", mapa_apc2),
                         (f"APC2, janela ampla r0 em [{janela_ampla_r[0]:g}, {janela_ampla_r[1]:g}], "
                          f"s0 em [{janela_ampla_s[0]:g}, {janela_ampla_s[1]:g}]", mapa_ampla)]:
        classes = classificar_fatores(mapa[3], referencia, distancia_classificacao)
        contagem = [sum(linha.count(k) for linha in classes) for k in range(len(referencia) + 1)]
        fracao, media, mediana, maximo = estatisticas_do_mapa(mapa[2], max_iteracoes_fractal)
        linhas += ["", f"{titulo}: média {media:.2f} it., máximo {maximo} it.",
                   "  para qual fator quadrático cada aproximação inicial converge:"]
        # Raízes associadas a cada fator de referência
        for k, (r_ref, s_ref) in enumerate(referencia, start=1):
            raizes_do_par = ", ".join(formatar_raiz(x) for x in ordenar_raizes(raizes_do_fator(r_ref, s_ref)))
            linhas.append(f"    fator {k}: (r, s) = ({r_ref:.5f}, {s_ref:.5f}), raízes {raizes_do_par}: "
                          f"{100.0 * contagem[k] / total:.2f}% dos pontos")
        linhas.append(f"    sem convergência (preto no gráfico): {100.0 * contagem[0] / total:.2f}% dos pontos")
    return linhas


def main():
    """Executa as análises, imprime o relatório e salva os arquivos."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    mapa_apc2, mapa_7a_ordem, mapa_ampla = calcular_mapas()
    relatorio = ["PPC2 - Método de Bairstow e fractal de Bairstow"]
    relatorio += analise_polinomio_da_apc2()
    relatorio += analise_validacao()
    relatorio += analise_convergencia()
    relatorio += analise_robustez_7a_ordem()
    relatorio += analise_sistema_fisico()
    relatorio += analise_fractal(mapa_apc2, mapa_7a_ordem, mapa_ampla)

    texto = "\n".join(relatorio)
    print(texto)
    with open(os.path.join(pasta_de_saida, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
