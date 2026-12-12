"""
main.py

PPC4 - Otimização das potências de N aquecedores numa barra metálica pelo método do aclive
máximo (gradiente descendente) com passo ótimo.

O que este script faz (os números são as partes do enunciado do PPC):
    1. Teste obrigatório: com Q = 0 a barra inteira deve ficar em T_inf (item 3);
    2. Verifica o gradiente analítico por diferenças finitas centrais (item 7);
    3. Roda o aclive máximo para lambda = 0,001; 0,02 e 0,2 (itens 10 e 11);
    4. Mostra os resultados do caso base (Q*, J(Q0), J(Q*), ||grad J(Q*)||, iterações);
    5. Faz verificações extras que apoiam as respostas do item 12 (acoplamento entre
       volumes, direção de descida, condicionamento da Hessiana, otimalidade, simetria);
    6. Imprime tudo no console e salva o relatório e a tabela de soluções em outputs/.
       As figuras são feitas por graficos.py.

Os dados físicos estão em problema_barra.py, o modelo e o gradiente em modelo_termico.py, o
método de otimização em gradiente_descendente.py e o solver tridiagonal em algoritmo_thomas.py.

Como executar (dentro da pasta PPC_04_Aclive_Maximo_Barra):
    python main.py
"""

import math     # cos (autovalores) e pi
import os       # só para montar o caminho da pasta outputs
import random   # perturbações aleatórias do teste de otimalidade (gerador com semente fixa)

from modelo_termico import (
    preparar_sistema, calcular_temperaturas, funcao_objetivo, avaliar, resolver,
)
from gradiente_descendente import gradiente_descendente
from operacoes_vetoriais import produto_escalar
from problema_barra import (
    comprimento_barra, condutividade_termica, area_secao, perimetro_secao,
    coeficiente_conveccao, temperatura_ambiente, numero_de_volumes, escala_temperatura,
    escala_potencia, peso_base, pesos_investigados, tolerancia_gradiente, max_iteracoes,
    largura_volume, condutancia_entre_volumes, condutancia_convectiva, posicoes_dos_centros,
    temperatura_desejada,
)

# ---------------------------------------------------------------------------
# Configuração das verificações
# ---------------------------------------------------------------------------
tolerancia_teste_q_zero = 1.0e-10     # [K] erro máximo aceito no teste com Q = 0
potencia_do_teste_gradiente = 0.5     # [W] Q_i usado na verificação do gradiente (item 7)
epsilon_diferencas_finitas = 1.0e-5   # [W] passo das diferenças finitas centrais (item 7)
componentes_exibidas = [0, numero_de_volumes // 2 - 1, numero_de_volumes - 1]   # primeira, do meio, última
passo_derivada_direcional = 1.0e-6    # passo da derivada de J(Q - alpha g) em alpha = 0
passo_teste_de_descida = 1.0e-3       # alpha pequeno para conferir que J diminui
volume_aquecido_no_acoplamento = numero_de_volumes // 2 - 1   # índice do aquecedor ligado (o 10o)
volumes_exibidos_no_acoplamento = [0, 4, 9, 14, 19]           # índices mostrados na tabela
numero_de_perturbacoes = 1000         # perturbações aleatórias do teste de otimalidade
amplitude_das_perturbacoes = 0.05     # [W] cada componente sorteada em [-a, a]
semente_das_perturbacoes = 2026       # semente fixa: o teste dá sempre o mesmo resultado


def linha_de_titulo(texto):
    """Cabeçalho de seção do relatório (três linhas)."""
    return ["", "=" * 78, texto, "=" * 78]


def autovalores_da_matriz():
    """
    Autovalores de A, em forma fechada: mu_j = C + 2G (1 - cos(j pi / N)), j = 0, ..., N-1.

    A parte 2G(1 - cos(j pi / N)) é a da matriz tridiagonal com extremidades isoladas
    (a "Laplaciana de Neumann"), e a convecção desloca todos por C. Como C > 0, todos são
    positivos, e A é definida positiva, como diz o enunciado.
    """
    return [condutancia_convectiva
            + 2.0 * condutancia_entre_volumes * (1.0 - math.cos(j * math.pi / numero_de_volumes))
            for j in range(numero_de_volumes)]


def autovalores_da_hessiana(peso_lambda):
    """
    Autovalores da Hessiana de J: H = A^-2 / DT_ref^2 + (lambda / Q_ref^2) I.
    Os autovetores são os de A, então h_j = 1 / (mu_j^2 DT_ref^2) + lambda / Q_ref^2.
    """
    return [1.0 / (mu ** 2 * escala_temperatura ** 2) + peso_lambda / escala_potencia ** 2
            for mu in autovalores_da_matriz()]


def numero_de_condicao_da_hessiana(peso_lambda):
    """kappa(H) = maior autovalor / menor autovalor; governa a velocidade do aclive máximo."""
    autovalores = autovalores_da_hessiana(peso_lambda)
    return max(autovalores) / min(autovalores)


def analise_parametros():
    """Dados do problema e grandezas da malha."""
    return ["PPC4 - aclive máximo com passo ótimo (barra aquecida)", "",
            "=" * 78, "DADOS", "=" * 78,
            f"L = {comprimento_barra:g} m | k = {condutividade_termica:g} W/(m K) | Ac = {area_secao:.1e} m2 | "
            f"P = {perimetro_secao:g} m | h = {coeficiente_conveccao:g} W/(m2 K) | T_inf = {temperatura_ambiente:g} C",
            f"N = {numero_de_volumes} volumes | DT_ref = {escala_temperatura:g} K | Q_ref = {escala_potencia:g} W | "
            f"lambda base = {peso_base:g} | tolerância = {tolerancia_gradiente:g} | máximo de {max_iteracoes} iterações",
            f"dx = {largura_volume:.4f} m | G = k Ac/dx = {condutancia_entre_volumes:.4f} W/K | "
            f"C = h P dx = {condutancia_convectiva:.4f} W/K",
            f"T_d: máximo {max(temperatura_desejada):.2f} C (centro), mínimo {min(temperatura_desejada):.2f} C (pontas)"]


def teste_q_zero(sistema):
    """Teste obrigatório (item 3): com Q = 0 todas as temperaturas devem ser T_inf."""
    temperaturas = calcular_temperaturas(sistema, [0.0] * numero_de_volumes)
    erro_maximo = max(abs(t - temperatura_ambiente) for t in temperaturas)
    linhas = linha_de_titulo("TESTE OBRIGATÓRIO: Q = 0")
    linhas.append(f"max |T_i - T_inf| = {erro_maximo:.3e} K")
    # Sem aquecimento, toda a barra deve ficar na temperatura ambiente
    if erro_maximo < tolerancia_teste_q_zero:
        linhas.append("OK: sem aquecimento a barra fica na temperatura ambiente.")
    else:
        linhas.append("ATENÇÃO: o resultado não é T_inf; há erro na implementação.")
    return linhas


def verificar_gradiente(sistema):
    """Compara o gradiente analítico com diferenças finitas centrais (item 7)."""
    potencias = [potencia_do_teste_gradiente] * numero_de_volumes
    _, _, gradiente_analitico = avaliar(sistema, potencias, peso_base)

    gradiente_numerico = []
    # Gradiente numérico por diferença central, uma potência de cada vez
    for i in range(numero_de_volumes):
        potencias_mais = potencias[:]
        potencias_menos = potencias[:]
        potencias_mais[i] += epsilon_diferencas_finitas
        potencias_menos[i] -= epsilon_diferencas_finitas
        j_mais = funcao_objetivo(calcular_temperaturas(sistema, potencias_mais), potencias_mais, peso_base)
        j_menos = funcao_objetivo(calcular_temperaturas(sistema, potencias_menos), potencias_menos, peso_base)
        gradiente_numerico.append((j_mais - j_menos) / (2.0 * epsilon_diferencas_finitas))

    erros_relativos = [abs(n - a) / abs(a) for n, a in zip(gradiente_numerico, gradiente_analitico)]
    linhas = linha_de_titulo(f"VERIFICAÇÃO DO GRADIENTE (Q_i = {potencia_do_teste_gradiente:g} W, "
                             f"lambda = {peso_base:g}, eps = {epsilon_diferencas_finitas:g} W)")
    linhas.append(f"{'componente':>10} | {'dif. finitas':>16} | {'analítico':>16} | {'erro relativo':>13}")
    linhas.append("-" * 66)
    # Compara o gradiente numérico com o analítico nas componentes escolhidas
    for i in componentes_exibidas:
        linhas.append(f"{i + 1:>10} | {gradiente_numerico[i]:>+16.10e} | {gradiente_analitico[i]:>+16.10e} | "
                      f"{erros_relativos[i]:>13.2e}")
    linhas.append(f"Maior erro relativo entre as {numero_de_volumes} componentes: {max(erros_relativos):.2e}")
    return linhas


def verificar_direcao_de_descida(sistema):
    """
    Item 12.3: derivada de J(Q - alpha g) em alpha = 0 deve ser -g.g (< 0), então andar um
    pouco na direção -g diminui J. Conferido por diferenças finitas centrais em alpha.
    """
    potencias = [potencia_do_teste_gradiente] * numero_de_volumes
    _, j_inicial, gradiente = avaliar(sistema, potencias, peso_base)

    def j_ao_longo_da_direcao(passo):
        deslocadas = [q - passo * gi for q, gi in zip(potencias, gradiente)]
        return funcao_objetivo(calcular_temperaturas(sistema, deslocadas), deslocadas, peso_base)

    derivada_numerica = ((j_ao_longo_da_direcao(passo_derivada_direcional)
                          - j_ao_longo_da_direcao(-passo_derivada_direcional))
                         / (2.0 * passo_derivada_direcional))
    menos_gg = -produto_escalar(gradiente, gradiente)
    return (linha_de_titulo(f"DIREÇÃO DE DESCIDA (Q_i = {potencia_do_teste_gradiente:g} W, lambda = {peso_base:g})")
            + [f"dJ/d(alpha) em alpha = 0: numérico = {derivada_numerica:.6e} | -g.g = {menos_gg:.6e}",
               f"J(Q) = {j_inicial:.8f} | J(Q - {passo_teste_de_descida:g} g) = {j_ao_longo_da_direcao(passo_teste_de_descida):.8f}"])


def analise_acoplamento(sistema):
    """
    Item 12.1: liga só um aquecedor (1 W) e mostra o aquecimento de todos os volumes.
    Isso é a coluna j da matriz A^-1 (matriz de sensibilidades), obtida resolvendo
    A t = e_j com Thomas, sem inverter nada.
    """
    vetor_unitario = [0.0] * numero_de_volumes
    vetor_unitario[volume_aquecido_no_acoplamento] = 1.0
    aquecimento = resolver(sistema, vetor_unitario)
    aquecimento_no_aquecedor = aquecimento[volume_aquecido_no_acoplamento]
    parametro_da_aleta = math.sqrt(coeficiente_conveccao * perimetro_secao
                                   / (condutividade_termica * area_secao))
    linhas = linha_de_titulo(f"ACOPLAMENTO ENTRE VOLUMES: só o aquecedor {volume_aquecido_no_acoplamento + 1} "
                             f"ligado, Q = 1 W")
    linhas.append(f"Comprimento de decaimento 1/m = sqrt(k Ac/(h P)) = {1.0 / parametro_da_aleta * 100:.2f} cm "
                  f"({1.0 / parametro_da_aleta / largura_volume:.1f} volumes)")
    linhas.append(f"{'volume':>7} | {'x [m]':>7} | {'T - T_inf [K]':>14} | {'relativo ao aquecido':>20}")
    linhas.append("-" * 58)
    # Aquecimento de cada volume quando só um aquecedor está ligado (mostra o acoplamento)
    for i in volumes_exibidos_no_acoplamento:
        linhas.append(f"{i + 1:>7} | {posicoes_dos_centros[i]:>7.4f} | {aquecimento[i]:>14.5f} | "
                      f"{aquecimento[i] / aquecimento_no_aquecedor:>20.4f}")
    return linhas, aquecimento


def resolver_todos_os_pesos(sistema):
    """Roda o aclive máximo para cada lambda de pesos_investigados (sem ajuste manual entre os casos)."""
    return [gradiente_descendente(sistema, peso) for peso in pesos_investigados]


def relatar_caso_base(resultado):
    """Resultados pedidos no item 10 (caso lambda base)."""
    linhas = linha_de_titulo(f"CASO BASE (lambda = {resultado['peso_lambda']:g})")
    # Convergiu: informa as iterações; senão, avisa que parou pelo limite
    if resultado["convergiu"]:
        linhas.append(f"Convergiu em {resultado['iteracoes']} iterações.")
    else:
        linhas.append(f"NÃO CONVERGIU em {max_iteracoes} iterações.")
    linhas += [f"J(Q0)          = {resultado['j_inicial']:.8f}",
               f"J(Q*)          = {resultado['j_final']:.8f}",
               f"||grad J(Q*)|| = {resultado['norma_gradiente']:.3e}",
               "Q* [W] e T [C], i = 1..N:"]
    # Potência e temperatura de cada volume no caso base
    for i in range(numero_de_volumes):
        linhas.append(f"  Q[{i + 1:>2}] = {resultado['potencias'][i]:>+9.6f}   "
                      f"T[{i + 1:>2}] = {resultado['temperaturas'][i]:>7.3f}   "
                      f"T_d = {temperatura_desejada[i]:>7.3f}   (x = {posicoes_dos_centros[i]:.4f} m)")
    return linhas


def assimetria_das_potencias(potencias):
    """Maior |Q_i - Q_{N+1-i}|: o problema é simétrico em torno do centro da barra."""
    return max(abs(potencias[i] - potencias[numero_de_volumes - 1 - i]) for i in range(numero_de_volumes))


def tabela_de_convergencia(resultados):
    """Item 11: iterações, J, condicionamento da Hessiana."""
    linhas = linha_de_titulo("INVESTIGAÇÃO DO PESO DA PENALIZAÇÃO (item 11) - convergência")
    linhas.append(f"{'lambda':>7} | {'iterações':>9} | {'convergiu':>9} | {'J(Q*)':>10} | {'||grad J||':>10} | {'kappa(H)':>9}")
    linhas.append("-" * 70)
    # Uma linha da tabela por valor de lambda
    for r in resultados:
        linhas.append(f"{r['peso_lambda']:>7g} | {r['iteracoes']:>9} | {str(r['convergiu']):>9} | "
                      f"{r['j_final']:>10.6f} | {r['norma_gradiente']:>10.2e} | "
                      f"{numero_de_condicao_da_hessiana(r['peso_lambda']):>9.1f}")
    return linhas


def tabela_fisica(resultados):
    """Item 11: erro térmico, norma das potências e potências negativas."""
    linhas = linha_de_titulo("INVESTIGAÇÃO DO PESO DA PENALIZAÇÃO (item 11) - temperatura e potências")
    linhas.append(f"{'lambda':>7} | {'E_T [K]':>8} | {'||Q||_2 [W]':>11} | {'min Q [W]':>9} | {'Q<0':>4} | "
                  f"{'T_max [C]':>9} | {'J_T':>9} | {'J_Q':>9} | {'assimetria Q':>12}")
    linhas.append("-" * 101)
    # Separa J em termo de temperatura e termo de potência, para cada lambda
    for r in resultados:
        peso = r["peso_lambda"]
        termo_de_potencia = 0.5 * peso * r["norma_potencias"] ** 2 / escala_potencia ** 2
        termo_termico = r["j_final"] - termo_de_potencia
        negativas = sum(1 for q in r["potencias"] if q < 0.0)
        linhas.append(f"{peso:>7g} | {r['erro_termico']:>8.4f} | {r['norma_potencias']:>11.4f} | "
                      f"{min(r['potencias']):>9.4f} | {negativas:>4} | {max(r['temperaturas']):>9.3f} | "
                      f"{termo_termico:>9.6f} | {termo_de_potencia:>9.6f} | {assimetria_das_potencias(r['potencias']):>12.2e}")
    linhas.append(f"(T_d tem máximo de {max(temperatura_desejada):.3f} C; J_T = r.r/(2 DT_ref^2) e J_Q = lambda Q.Q/(2 Q_ref^2))")
    return linhas


def verificar_otimalidade(sistema, resultados):
    """
    Teste independente do aclive máximo: J é convexa, então em Q* nenhuma perturbação pode
    diminuir J. Sorteia perturbações aleatórias em torno de Q* e confere que J aumenta.
    """
    gerador = random.Random(semente_das_perturbacoes)
    linhas = linha_de_titulo(f"OTIMALIDADE: {numero_de_perturbacoes} perturbações aleatórias de até "
                             f"{amplitude_das_perturbacoes:g} W por componente")
    linhas.append(f"{'lambda':>7} | {'menor J(Q*+d) - J(Q*)':>22} | {'perturbações que diminuem J':>28}")
    linhas.append("-" * 64)
    # Confere o mínimo de cada lambda com perturbações aleatórias em torno de Q*
    for r in resultados:
        peso = r["peso_lambda"]
        j_otimo = funcao_objetivo(calcular_temperaturas(sistema, r["potencias"]), r["potencias"], peso)
        menor_aumento = None
        que_diminuem = 0
        # Perturba todas as potências ao mesmo tempo e recalcula J
        for _ in range(numero_de_perturbacoes):
            perturbadas = [q + gerador.uniform(-amplitude_das_perturbacoes, amplitude_das_perturbacoes)
                           for q in r["potencias"]]
            variacao = funcao_objetivo(calcular_temperaturas(sistema, perturbadas), perturbadas, peso) - j_otimo
            # Uma perturbação que diminui J indicaria que Q* não é mínimo
            if variacao <= 0.0:
                que_diminuem += 1
            # Guarda o menor aumento de J observado
            if menor_aumento is None or variacao < menor_aumento:
                menor_aumento = variacao
        linhas.append(f"{peso:>7g} | {menor_aumento:>22.3e} | {que_diminuem:>28}")
    return linhas


def salvar_solucoes(resultados, caminho):
    """Tabela x, T_d e (T, Q) de cada lambda, em colunas, para reuso em outras ferramentas."""
    cabecalho = f"{'i':>3} {'x [m]':>9} {'T_d [C]':>9}"
    # Cabeçalho com uma coluna de T e uma de Q para cada lambda
    for r in resultados:
        cabecalho += f" {'T(l=' + format(r['peso_lambda'], 'g') + ') [C]':>14} {'Q(l=' + format(r['peso_lambda'], 'g') + ') [W]':>14}"
    with open(caminho, "w", encoding="utf-8") as arquivo:
        arquivo.write(cabecalho + "\n")
        # Uma linha do arquivo por volume da barra
        for i in range(numero_de_volumes):
            linha = f"{i + 1:>3} {posicoes_dos_centros[i]:>9.4f} {temperatura_desejada[i]:>9.4f}"
            # com a temperatura e a potência de cada lambda
            for r in resultados:
                linha += f" {r['temperaturas'][i]:>14.6f} {r['potencias'][i]:>+14.6f}"
            arquivo.write(linha + "\n")


def main():
    """Executa os testes, otimiza para cada lambda, imprime o relatório e salva os arquivos."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    sistema = preparar_sistema()
    resultados = resolver_todos_os_pesos(sistema)
    resultado_base = next(r for r in resultados if r["peso_lambda"] == peso_base)
    linhas_acoplamento, _ = analise_acoplamento(sistema)

    relatorio = analise_parametros()
    relatorio += teste_q_zero(sistema)
    relatorio += verificar_gradiente(sistema)
    relatorio += verificar_direcao_de_descida(sistema)
    relatorio += linhas_acoplamento
    relatorio += relatar_caso_base(resultado_base)
    relatorio += tabela_de_convergencia(resultados)
    relatorio += tabela_fisica(resultados)
    relatorio += verificar_otimalidade(sistema, resultados)

    texto = "\n".join(relatorio)
    print(texto)
    with open(os.path.join(pasta_de_saida, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")
    salvar_solucoes(resultados, os.path.join(pasta_de_saida, "solucoes_por_lambda.txt"))


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
