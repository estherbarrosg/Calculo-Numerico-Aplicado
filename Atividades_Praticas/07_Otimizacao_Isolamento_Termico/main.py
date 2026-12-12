"""
main.py

Atividade Prática 07 - Otimização unidimensional da espessura de isolamento térmico de uma
tubulação: razão áurea e interpolação quadrática (sem derivadas analíticas).

O que este script faz (os números são as partes do enunciado):
    1. Dados e exploração numérica de C(e) em e = 0, 0,02, ..., 0,12 m (itens 1 a 4);
    2. Razão áurea com tolerância de 1e-6 m (itens 5 e 6);
    3. Interpolação quadrática com proteções (itens 7 e 8);
    4. Tabela comparativa e estudo de diferentes pontos iniciais (item 9 e questão 12d);
    5. Estudo do preço da energia p_E (item 10) e do tempo de operação (questão 12f);
    6. Raio crítico e verificação física (item 11);
    7. Verificações independentes: varredura fina da função, derivada numérica no ótimo
       (só para conferir, não para localizar o mínimo) e número teórico de iterações;
    8. Imprime tudo no console e salva o relatório em outputs/resultados.txt.
       As figuras são feitas por graficos.py.

O modelo está em problema_isolamento.py e os métodos em metodos_otimizacao.py.

Como executar (dentro da pasta 07_Otimizacao_Isolamento_Termico):
    python main.py
"""

import math  # log e ceil: número teórico de iterações
import os    # só para montar o caminho da pasta outputs

from problema_isolamento import (
    raio_externo_tubo, comprimento_tubo, temperatura_interface, temperatura_ambiente,
    condutividade_isolante, coeficiente_conveccao, tempo_operacao_base, preco_energia_base,
    custo_isolante_por_volume, espessura_minima, espessura_maxima,
    perda_de_calor_por_comprimento, custo_de_energia, custo_do_isolante, custo_total,
    criar_funcao_custo, raio_critico,
)
from metodos_otimizacao import razao_aurea, interpolacao_quadratica, razao_aurea_tau

# ---------------------------------------------------------------------------
# Configuração (itens do enunciado)
# ---------------------------------------------------------------------------
espessuras_de_exploracao = [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12]   # [m] item 4
tolerancia_espessura = 1.0e-6          # [m] tolerância de ambos os métodos (item 5)
max_iteracoes = 200                    # limite de iterações (item 5)
tripla_inicial = (0.04, 0.07, 0.11)    # [m] item 7
triplas_alternativas = [(0.01, 0.06, 0.12), (0.05, 0.08, 0.12), (0.06, 0.07, 0.08),
                        (0.02, 0.05, 0.10), (0.03, 0.04, 0.05), (0.0, 0.03, 0.12)]   # [m] questão 12d
precos_investigados = [0.35, 0.70, 1.05, 1.40]            # [R$/kWh] item 10
tempos_investigados = [30000.0, 15000.0, 7500.0, 3000.0, 1000.0]   # [h] questão 12f
# Verificações independentes
pontos_da_varredura_fina = 12001       # varredura de C em [0, 0,12] com passo de 1e-5 m
tolerancia_de_referencia = 1.0e-10     # [m] razão áurea muito apertada, usada como referência
passo_da_derivada_numerica = 1.0e-5    # [m] diferença central para dC/de
passo_da_segunda_diferenca = 1.0e-4    # [m] diferença central para d2C/de2


def linha_de_titulo(texto):
    """Cabeçalho de seção do relatório (três linhas)."""
    return ["", "=" * 78, texto, "=" * 78]


def varredura_fina(funcao):
    """
    Avalia a função em pontos_da_varredura_fina pontos igualmente espaçados de
    [espessura_minima, espessura_maxima] e devolve o ponto de menor valor e esse valor.
    É uma verificação independente (força bruta), sem derivadas.
    """
    passo = (espessura_maxima - espessura_minima) / (pontos_da_varredura_fina - 1)
    melhor_ponto = espessura_minima
    melhor_valor = funcao(melhor_ponto)
    # Avalia o custo em pontos igualmente espaçados para ter uma referência do mínimo
    for i in range(1, pontos_da_varredura_fina):
        ponto = espessura_minima + i * passo
        valor = funcao(ponto)
        # Guarda o ponto de menor custo encontrado até agora
        if valor < melhor_valor:
            melhor_ponto, melhor_valor = ponto, valor
    return melhor_ponto, melhor_valor


def analise_parametros():
    """Dados do problema (Tabela 1 do enunciado) e verificação do ponto e = 0."""
    perda_sem_isolante = perda_de_calor_por_comprimento(0.0)
    perda_esperada = (temperatura_interface - temperatura_ambiente) * 2.0 * math.pi * coeficiente_conveccao * raio_externo_tubo
    return ["Atividade Prática 07 - Espessura ótima de isolamento térmico (razão áurea e interpolação quadrática)",
            *linha_de_titulo("DADOS"),
            f"r1 = {raio_externo_tubo:g} m | L = {comprimento_tubo:g} m | Ti = {temperatura_interface:g} C | "
            f"T_inf = {temperatura_ambiente:g} C | k = {condutividade_isolante:g} W/(m K) | h = {coeficiente_conveccao:g} W/(m2 K)",
            f"t = {tempo_operacao_base:g} h | p_E = {preco_energia_base:g} R$/kWh | c_I = {custo_isolante_por_volume:g} R$/m3 | "
            f"e em [{espessura_minima:g}, {espessura_maxima:g}] m",
            f"Conferência em e = 0 (sem isolante, só convecção): q' = {perda_sem_isolante:.4f} W/m, "
            f"esperado (Ti - T_inf) 2 pi h r1 = {perda_esperada:.4f} W/m"]


def exploracao_numerica(funcao_custo):
    """Item 4: C, C_E e C_I em e = 0, 0,02, ..., 0,12 m."""
    linhas = linha_de_titulo("ITEM 4 - Exploração numérica de C(e)")
    linhas.append(f"{'e [m]':>7} | {'q [W/m]':>9} | {'C_E [R$]':>11} | {'C_I [R$]':>11} | {'C [R$]':>11}")
    linhas.append("-" * 60)
    custos = []
    # Uma linha da tabela por espessura: custo de energia, de isolante e total
    for espessura in espessuras_de_exploracao:
        c_e = custo_de_energia(espessura, preco_energia_base, tempo_operacao_base)
        c_i = custo_do_isolante(espessura)
        custos.append(funcao_custo(espessura))
        linhas.append(f"{espessura:>7.2f} | {perda_de_calor_por_comprimento(espessura):>9.2f} | {c_e:>11.2f} | "
                      f"{c_i:>11.2f} | {custos[-1]:>11.2f}")
    i_menor = custos.index(min(custos))
    linhas.append(f"Menor valor entre estes pontos: e = {espessuras_de_exploracao[i_menor]:g} m "
                  f"(R$ {custos[i_menor]:.2f}); o mínimo está entre "
                  f"{espessuras_de_exploracao[i_menor - 1]:g} e {espessuras_de_exploracao[i_menor + 1]:g} m.")
    return linhas


def relatar_razao_aurea(resultado):
    """Itens 5 e 6: iterações e resultado da razão áurea."""
    linhas = linha_de_titulo(f"ITENS 5 E 6 - Razão áurea (tolerância {tolerancia_espessura:g} m, "
                             f"limite de {max_iteracoes} iterações)")
    linhas.append(f"tau = (raiz(5) - 1)/2 = {razao_aurea_tau:.6f}")
    linhas.append(f"{'iter':>4} | {'a [m]':>10} | {'b [m]':>10} | {'(a+b)/2 [m]':>12} | {'b - a [m]':>11} | {'avaliações':>10}")
    linhas.append("-" * 70)
    # Uma linha da tabela por iteração da razão áurea
    for iteracao, a, b, avaliacoes in resultado["historico"]:
        linhas.append(f"{iteracao:>4} | {a:>10.6f} | {b:>10.6f} | {(a + b) / 2.0:>12.6f} | {b - a:>11.3e} | {avaliacoes:>10}")
    linhas += [f"e_min = {resultado['ponto_otimo']:.8f} m | C(e_min) = R$ {resultado['valor_otimo']:.2f}",
               f"Iterações: {resultado['iteracoes']} | avaliações de C: {resultado['avaliacoes']} "
               f"(2 iniciais + {resultado['iteracoes']} das iterações + 1 em e_min)",
               f"Situação: {resultado['situacao']}"]
    return linhas


def relatar_interpolacao(resultado, titulo):
    """Itens 7 e 8: iterações da interpolação quadrática, com a tripla depois de cada atualização."""
    linhas = linha_de_titulo(titulo)
    linhas.append(f"{'iter':>4} | {'passo':>11} | {'x_novo [m]':>11} | {'C(x_novo)':>12} | {'x1':>9} | {'x2':>9} | "
                  f"{'x3':>9} | {'x3 - x1':>9} | {'|dx2|':>9}")
    linhas.append("-" * 104)
    # Uma linha da tabela por iteração da interpolação quadrática
    for linha in resultado["historico"]:
        linhas.append(f"{linha['iteracao']:>4} | {linha['tipo_de_passo']:>11} | {linha['x_novo']:>11.8f} | "
                      f"{linha['f_novo']:>12.4f} | {linha['x1']:>9.6f} | {linha['x2']:>9.6f} | {linha['x3']:>9.6f} | "
                      f"{linha['largura']:>9.2e} | {linha['variacao_x2']:>9.2e}")
    linhas += [f"e_min = {resultado['ponto_otimo']:.8f} m | C(e_min) = R$ {resultado['valor_otimo']:.2f}",
               f"Iterações: {resultado['iteracoes']} | avaliações de C: {resultado['avaliacoes']} "
               f"(3 iniciais + 1 por iteração) | passos de proteção (razão áurea): {len(resultado['protecoes'])}",
               f"Situação: {resultado['situacao']}"]
    return linhas


def tabela_comparativa(res_aurea, res_quadratica, res_estrito):
    """Item 9: razão áurea x interpolação quadrática (e a interpolação no modo estrito)."""
    colunas = ["Razão áurea", "Interp. quadrática", "Interp. (modo estrito)"]
    resultados = [res_aurea, res_quadratica, res_estrito]
    linhas = linha_de_titulo("ITEM 9 - Comparação dos métodos (mesma tolerância em espessura)")
    linhas.append(f"{'Resultado':<26} | " + " | ".join(f"{c:^23}" for c in colunas))
    linhas.append("-" * 26 + "-+-" + "-+-".join(["-" * 23] * 3))
    linhas.append(f"{'Espessura ótima (m)':<26} | " + " | ".join(f"{r['ponto_otimo']:^23.8f}" for r in resultados))
    linhas.append(f"{'Custo mínimo (R$)':<26} | " + " | ".join(f"{r['valor_otimo']:^23.4f}" for r in resultados))
    linhas.append(f"{'Número de iterações':<26} | " + " | ".join(f"{r['iteracoes']:^23}" for r in resultados))
    linhas.append(f"{'Avaliações de C(e)':<26} | " + " | ".join(f"{r['avaliacoes']:^23}" for r in resultados))
    linhas.append(f"{'Passos de proteção':<26} | {'-':^23} | {len(res_quadratica['protecoes']):^23} | {len(res_estrito['protecoes']):^23}")
    linhas.append("Situação:")
    # Situação final de cada método (convergiu ou não, e por quê)
    for coluna, resultado in zip(colunas, resultados):
        linhas.append(f"  {coluna}: {resultado['situacao']}")
    return linhas


def estudo_de_pontos_iniciais(funcao_custo):
    """Questão 12d: a interpolação com outras triplas iniciais (válidas e inválidas), nos dois modos de parada."""
    linhas = linha_de_titulo("QUESTÃO 12d - Interpolação quadrática com outros pontos iniciais")
    linhas.append(f"{'x1':>6} {'x2':>6} {'x3':>6} | {'situação da tripla':<22} | {'e_min [m]':>11} | "
                  f"{'iter':>4} | {'aval. (vértice)':>15} | {'aval. (estrito)':>15}")
    linhas.append("-" * 102)
    # Testa a tripla do enunciado e as alternativas, nos dois modos de parada
    for tripla in [tripla_inicial] + triplas_alternativas:
        prefixo = f"{tripla[0]:>6.2f} {tripla[1]:>6.2f} {tripla[2]:>6.2f} | "
        try:
            res_vertice = interpolacao_quadratica(funcao_custo, *tripla, tolerancia_espessura, max_iteracoes, True)
            res_estrito = interpolacao_quadratica(funcao_custo, *tripla, tolerancia_espessura, max_iteracoes, False)
        except ValueError:
            linhas.append(prefixo + f"{'inválida (não prende)':<22} | {'-':>11} | {'-':>4} | {'-':>15} | {'-':>15}")
            continue
        linhas.append(prefixo + f"{'válida':<22} | {res_vertice['ponto_otimo']:>11.8f} | {res_vertice['iteracoes']:>4} | "
                      f"{res_vertice['avaliacoes']:>15} | {res_estrito['avaliacoes']:>15}")
    linhas.append("Triplas inválidas são recusadas pela verificação do item 7 (C(x2) deve ser menor que C(x1) e C(x3)).")
    return linhas


def estudar_precos():
    """Item 10: razão áurea para cada preço da energia, sem alterar nenhuma variável global."""
    estudo = []
    # Repete a otimização para cada preço de energia
    for preco in precos_investigados:
        funcao_custo = criar_funcao_custo(preco_energia=preco)
        resultado = razao_aurea(funcao_custo, espessura_minima, espessura_maxima,
                                tolerancia_espessura, max_iteracoes)
        espessura = resultado["ponto_otimo"]
        ponto_da_varredura, _ = varredura_fina(funcao_custo)
        estudo.append({"preco": preco, "espessura_otima": espessura,
                       "espessura_da_varredura": ponto_da_varredura,
                       "custo_de_energia": custo_de_energia(espessura, preco, tempo_operacao_base),
                       "custo_do_isolante": custo_do_isolante(espessura),
                       "custo_total": resultado["valor_otimo"],
                       "iteracoes": resultado["iteracoes"], "avaliacoes": resultado["avaliacoes"]})
    return estudo


def relatar_precos(estudo):
    """Item 10: tabela do estudo de preço."""
    linhas = linha_de_titulo("ITEM 10 - Efeito do preço da energia (razão áurea, demais parâmetros fixos)")
    linhas.append(f"{'p_E [R$/kWh]':>12} | {'e_ótimo [m]':>11} | {'varredura [m]':>13} | {'C_E [R$]':>10} | "
                  f"{'C_I [R$]':>10} | {'C [R$]':>10} | {'C_E / C':>8} | {'aval.':>5}")
    linhas.append("-" * 100)
    # Uma linha da tabela por preço de energia
    for linha in estudo:
        linhas.append(f"{linha['preco']:>12.2f} | {linha['espessura_otima']:>11.6f} | {linha['espessura_da_varredura']:>13.5f} | "
                      f"{linha['custo_de_energia']:>10.2f} | {linha['custo_do_isolante']:>10.2f} | "
                      f"{linha['custo_total']:>10.2f} | {100.0 * linha['custo_de_energia'] / linha['custo_total']:>7.1f}% | "
                      f"{linha['avaliacoes']:>5}")
    linhas.append("(varredura = força bruta com passo de 1e-5 m, só para conferir a razão áurea)")
    return linhas


def estudar_tempos():
    """Questão 12f: espessura ótima para tempos de operação menores."""
    estudo = []
    # Repete a otimização para cada tempo de operação
    for tempo in tempos_investigados:
        funcao_custo = criar_funcao_custo(tempo_operacao=tempo)
        resultado = razao_aurea(funcao_custo, espessura_minima, espessura_maxima,
                                tolerancia_espessura, max_iteracoes)
        estudo.append({"tempo": tempo, "espessura_otima": resultado["ponto_otimo"],
                       "custo_total": resultado["valor_otimo"]})
    return estudo


def relatar_tempos(estudo):
    """Questão 12f: tabela e a equivalência entre p_E e t."""
    linhas = linha_de_titulo("QUESTÃO 12f - Efeito do tempo de operação (razão áurea, p_E = 0,70 R$/kWh)")
    linhas.append(f"{'t [h]':>8} | {'e_ótimo [m]':>11} | {'C [R$]':>10}")
    linhas.append("-" * 36)
    # Uma linha da tabela por tempo de operação
    for linha in estudo:
        linhas.append(f"{linha['tempo']:>8.0f} | {linha['espessura_otima']:>11.6f} | {linha['custo_total']:>10.2f}")
    # C_E depende só do produto p_E * t, então (p_E, t) e (p_E/2, 2t) dão o mesmo ótimo
    resultado_metade_do_preco = razao_aurea(criar_funcao_custo(preco_energia=preco_energia_base / 2.0),
                                            espessura_minima, espessura_maxima, tolerancia_espessura, max_iteracoes)
    resultado_metade_do_tempo = razao_aurea(criar_funcao_custo(tempo_operacao=tempo_operacao_base / 2.0),
                                            espessura_minima, espessura_maxima, tolerancia_espessura, max_iteracoes)
    linhas.append(f"C_E depende só do produto p_E t. Metade do tempo: e = {resultado_metade_do_tempo['ponto_otimo']:.8f} m | "
                  f"metade do preço: e = {resultado_metade_do_preco['ponto_otimo']:.8f} m")
    return linhas


def raio_critico_e_perda(res_aurea):
    """Item 11: raio crítico, e a perda de calor ao longo do intervalo."""
    raio_c = raio_critico()
    passo = (espessura_maxima - espessura_minima) / (pontos_da_varredura_fina - 1)
    perdas = [perda_de_calor_por_comprimento(espessura_minima + i * passo) for i in range(pontos_da_varredura_fina)]
    sempre_decrescente = all(perdas[i + 1] < perdas[i] for i in range(len(perdas) - 1))
    espessura = res_aurea["ponto_otimo"]
    perda_otima = perda_de_calor_por_comprimento(espessura)
    c_e_sem = custo_de_energia(0.0, preco_energia_base, tempo_operacao_base)
    c_e_otimo = custo_de_energia(espessura, preco_energia_base, tempo_operacao_base)
    return (linha_de_titulo("ITEM 11 - Raio crítico e consistência física")
            + [f"r_c = k/h = {condutividade_isolante:g}/{coeficiente_conveccao:g} = {raio_c:.5f} m | r1 = {raio_externo_tubo:.5f} m "
               f"=> r_c {'<' if raio_c < raio_externo_tubo else '>='} r1",
               f"q'(e) é estritamente decrescente em [0, {espessura_maxima:g}] m em {pontos_da_varredura_fina} pontos: {sempre_decrescente}",
               f"q'(0) = {perdas[0]:.2f} W/m | q'(e_ótimo) = {perda_otima:.2f} W/m "
               f"({100.0 * (1.0 - perda_otima / perdas[0]):.1f}% menos perda)",
               f"C_E(0) = R$ {c_e_sem:.2f} | C_E(e_ótimo) = R$ {c_e_otimo:.2f}",
               f"C(0) = R$ {custo_total(0.0):.2f} | C(e_ótimo) = R$ {res_aurea['valor_otimo']:.2f}"])


def verificacoes(funcao_custo, res_aurea, res_quadratica):
    """Verificações independentes dos resultados dos métodos."""
    espessura = res_aurea["ponto_otimo"]
    ponto_varredura, valor_varredura = varredura_fina(funcao_custo)
    referencia = razao_aurea(funcao_custo, espessura_minima, espessura_maxima,
                             tolerancia_de_referencia, max_iteracoes)
    h = passo_da_derivada_numerica
    derivada_otima = (funcao_custo(espessura + h) - funcao_custo(espessura - h)) / (2.0 * h)
    derivada_em_004 = (funcao_custo(0.04 + h) - funcao_custo(0.04 - h)) / (2.0 * h)
    hh = passo_da_segunda_diferenca
    segunda_derivada = (funcao_custo(espessura + hh) - 2.0 * funcao_custo(espessura) + funcao_custo(espessura - hh)) / hh ** 2
    iteracoes_previstas = math.ceil(math.log(tolerancia_espessura / (espessura_maxima - espessura_minima))
                                    / math.log(razao_aurea_tau))
    return (linha_de_titulo("VERIFICAÇÕES INDEPENDENTES")
            + [f"Referência (razão áurea com tolerância {tolerancia_de_referencia:g} m): e = {referencia['ponto_otimo']:.10f} m",
               f"  diferença para a razão áurea com 1e-6:      {abs(res_aurea['ponto_otimo'] - referencia['ponto_otimo']):.2e} m",
               f"  diferença para a interpolação quadrática:   {abs(res_quadratica['ponto_otimo'] - referencia['ponto_otimo']):.2e} m",
               f"Varredura fina ({pontos_da_varredura_fina} pontos): e = {ponto_varredura:.5f} m | C = R$ {valor_varredura:.2f} "
               f"(diferença para a razão áurea: {abs(ponto_varredura - espessura):.2e} m)",
               f"Derivada numérica (só para conferir, não usada na busca): dC/de em e_ótimo = {derivada_otima:.3e} R$/m, "
               f"contra {derivada_em_004:.3e} R$/m em e = 0,04 m",
               f"Segunda derivada numérica em e_ótimo: {segunda_derivada:.3e} R$/m2 (positiva: é um mínimo)",
               f"Iterações previstas pela razão áurea: ceil(ln(tol/(b - a))/ln tau) = {iteracoes_previstas} "
               f"(obtidas: {res_aurea['iteracoes']})"])


def salvar_curva_de_custo(funcao_custo, caminho, n_pontos=121):
    """Arquivo com e, C_E, C_I e C em n_pontos pontos de [0, 0,12] m."""
    with open(caminho, "w", encoding="utf-8") as arquivo:
        arquivo.write(f"{'e [m]':>10} {'C_E [R$]':>12} {'C_I [R$]':>12} {'C [R$]':>12}\n")
        # Grava a curva de custo em pontos igualmente espaçados para o gráfico
        for i in range(n_pontos):
            espessura = espessura_minima + i * (espessura_maxima - espessura_minima) / (n_pontos - 1)
            arquivo.write(f"{espessura:>10.5f} {custo_de_energia(espessura, preco_energia_base, tempo_operacao_base):>12.2f} "
                          f"{custo_do_isolante(espessura):>12.2f} {funcao_custo(espessura):>12.2f}\n")


def main():
    """Executa as análises, imprime o relatório e salva os arquivos."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    funcao_custo = criar_funcao_custo()
    res_aurea = razao_aurea(funcao_custo, espessura_minima, espessura_maxima, tolerancia_espessura, max_iteracoes)
    res_quadratica = interpolacao_quadratica(funcao_custo, *tripla_inicial, tolerancia_espessura, max_iteracoes, True)
    res_estrito = interpolacao_quadratica(funcao_custo, *tripla_inicial, tolerancia_espessura, max_iteracoes, False)

    relatorio = analise_parametros()
    relatorio += exploracao_numerica(funcao_custo)
    relatorio += relatar_razao_aurea(res_aurea)
    relatorio += relatar_interpolacao(res_quadratica, f"ITENS 7 E 8 - Interpolação quadrática, tripla inicial {tripla_inicial}")
    relatorio += relatar_interpolacao(res_estrito, "ITENS 7 E 8 - Interpolação quadrática em MODO ESTRITO (só a largura encerra)")
    relatorio += tabela_comparativa(res_aurea, res_quadratica, res_estrito)
    relatorio += estudo_de_pontos_iniciais(funcao_custo)
    relatorio += relatar_precos(estudar_precos())
    relatorio += relatar_tempos(estudar_tempos())
    relatorio += raio_critico_e_perda(res_aurea)
    relatorio += verificacoes(funcao_custo, res_aurea, res_quadratica)

    texto = "\n".join(relatorio)
    print(texto)
    with open(os.path.join(pasta_de_saida, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")
    salvar_curva_de_custo(funcao_custo, os.path.join(pasta_de_saida, "curva_de_custo.txt"))


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
