# -*- coding: utf-8 -*-
"""
main.py

Seleção e operação de uma bomba centrífuga. Resolve as seis questões do problema na
ordem do enunciado, mostra o relatório no console e grava os arquivos de outputs/:

  Q1  coeficientes da curva de rendimento (eliminação gaussiana com pivoteamento parcial)
  Q2  arquivo curva.dat e comparação da curva com os ensaios medidos
  Q3  ponto de melhor rendimento (razão áurea)
  Q4  faixa de operação aceitável (falsa posição e Bairstow)
  Q5  ponto de operação da instalação (Newton-Raphson e secante)
  Q6  vazão de menor consumo de energia (interpolação quadrática) e estudo em H0

Os dados e o modelo físico ficam em problema_bomba.py; os métodos, em metodos_numericos.py.
"""

import os
import sys     # sys.exit() encerra o programa mostrando uma mensagem

from problema_bomba import (ensaios, rendimento_minimo, rendimento, altura_bomba,
                            altura_instalacao, consumo_especifico, residuo_operacao,
                            derivada_residuo_operacao)
from metodos_numericos import (eliminacao_gauss_pivoteamento, residuo_sistema,
                               razao_aurea_maximo, falsa_posicao, bairstow,
                               newton_raphson, secante, interpolacao_quadratica)

# Pasta de saídas, ao lado deste arquivo (funciona de qualquer diretório)
pasta_saidas = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")

limite_pivo = 1e-12                  # pivô com valor absoluto menor que isso é tratado como nulo
desniveis_estudados = [15.0, 25.0, 35.0, 45.0]   # valores de H0 da tabela da Questão 6 [m]

linhas_relatorio = []                # tudo o que é mostrado no console, para outputs/resultados.txt


def escrever(texto=""):
    """Mostra a linha no console e a guarda para o arquivo de resultados."""
    print(texto)
    linhas_relatorio.append(texto)


def titulo(texto, primeiro=False):
    """Cabeçalho de cada questão (as seguintes à primeira começam com uma linha em branco)."""
    escrever("=" * 75 if primeiro else "\n" + "=" * 75)
    escrever(texto)
    escrever("=" * 75)


def escrever_tabela_iteracoes(historico):
    """Tabela (k, Q_k, f(Q_k), erro) do Newton-Raphson e da secante."""
    escrever(f"  {'k':>3} | {'Q_k':>14} | {'f(Q_k)':>12} | {'erro':>12}")
    # Uma linha por iteração registrada no histórico
    for k, vazao, f_vazao, erro in historico:
        escrever(f"  {k:3d} | {vazao:14.8f} | {f_vazao:12.4e} | {erro:12.4e}")


# ==============================================================================
# QUESTÃO 1: COEFICIENTES DA CURVA DE RENDIMENTO
# ==============================================================================
def questao_1():
    """Monta e resolve o sistema dos ensaios; devolve x = [a3, a2, a1, a0]."""
    titulo("QUESTÃO 1 - COEFICIENTES DA CURVA DE RENDIMENTO", primeiro=True)

    # Cada ensaio (Q, eta) vira UMA equação: a3*Q^3 + a2*Q^2 + a1*Q + a0 = eta.
    # A linha de A é [Q^3, Q^2, Q, 1] e o b dessa linha é o eta medido. Montar com
    # um laço evita erro de digitação (como o 6400 no lugar de 64000).
    matriz = []
    vetor = []
    # Uma equação por ensaio, na ordem da Tabela 1
    for vazao_medida, eta_medido in ensaios:
        matriz.append([vazao_medida**3, vazao_medida**2, vazao_medida, 1.0])
        vetor.append(eta_medido)
    n = len(vetor)   # número de equações (= número de incógnitas = 4)

    escrever("Sistema montado (equações na ordem da Tabela 1):")
    escrever("      coef. a3     coef. a2   coef. a1  coef. a0 |  b (eta)")
    # Uma linha por equação: coeficientes de A e, depois da barra, o termo de b
    for i in range(n):
        escrever(f"  {matriz[i][0]:10.1f} {matriz[i][1]:12.1f} {matriz[i][2]:10.1f} "
                 f"{matriz[i][3]:8.1f} | {vetor[i]:.3f}")

    # Pivô nulo: encerra com a mensagem levantada pelo método
    try:
        coeficientes, etapas = eliminacao_gauss_pivoteamento(matriz, vetor, limite_pivo)
    except ArithmeticError as erro:
        sys.exit(str(erro))

    escrever("\nEliminação progressiva (pivoteamento parcial):")
    # Uma linha por etapa: coluna k, linha escolhida como pivô e valor do pivô
    for k, linha_pivo, pivo in etapas:
        escrever(f"  Etapa k = {k}: linha pivô = {linha_pivo} | pivô = {pivo:.6e}")

    # Resíduo r = A x - b com a matriz e o vetor originais
    norma_residuo = max(abs(valor) for valor in residuo_sistema(matriz, vetor, coeficientes))

    nomes = ["a3", "a2", "a1", "a0"]
    escrever("\nCoeficientes encontrados:")
    # Um coeficiente por linha
    for i in range(n):
        escrever(f"  {nomes[i]} = {coeficientes[i]:.6e}")
    escrever(f"Norma infinito do resíduo: {norma_residuo:.3e}")

    # COMENTÁRIO EXIGIDO: com as equações na ordem da Tabela 1, a primeira linha é a de
    # Q = 0, que fica [0, 0, 0, 1]. Então A[0][0] = 0 e a eliminação ingênua tenta
    # dividir por zero ao calcular o multiplicador m = A[i][0]/A[0][0] (ZeroDivisionError).
    # O pivoteamento parcial resolve trocando essa linha com a de maior pivô (Q = 60).
    # O coeficiente a0 sai 0 porque o ensaio Q = 0 mede eta = 0.
    return coeficientes


# ==============================================================================
# QUESTÃO 2: ARQUIVO DE RESULTADOS E COMPARAÇÃO COM OS ENSAIOS
# ==============================================================================
def questao_2(coeficientes):
    """Grava outputs/curva.dat e compara a curva ajustada com os ensaios."""
    titulo("QUESTÃO 2 - ARQUIVO curva.dat E DESVIOS")

    with open(os.path.join(pasta_saidas, "curva.dat"), "w") as arquivo:
        # Cabeçalho: nome de cada coluna com a unidade entre parênteses
        arquivo.write("Q(m3/h)\teta(%)\tHb(m)\tHs(m)\n")
        # Uma linha por vazão inteira, de Q = 0 a 65 m³/h
        for vazao in range(66):
            # rendimento() é FRAÇÃO; multiplica por 100 para a coluna ficar em %
            arquivo.write(f"{vazao}\t{rendimento(vazao, coeficientes)*100:.4f}\t"
                          f"{altura_bomba(vazao):.4f}\t{altura_instalacao(vazao):.4f}\n")
    escrever("Arquivo 'outputs/curva.dat' gerado com sucesso!")

    maior_desvio = 0.0
    # Compara cada ensaio com o valor da curva ajustada
    for vazao_medida, eta_medido in ensaios:
        eta_calculado = rendimento(vazao_medida, coeficientes)
        desvio_pp = abs(eta_calculado - eta_medido) * 100    # em pontos percentuais (p.p.)
        # Guarda o maior desvio encontrado até agora
        if desvio_pp > maior_desvio:
            maior_desvio = desvio_pp
        escrever(f"Q = {vazao_medida:4.1f} m3/h | medido: {eta_medido*100:6.2f} % | "
                 f"calculado: {eta_calculado*100:6.2f} % | desvio: {desvio_pp:.2e} p.p.")
    escrever(f"Maior desvio observado: {maior_desvio:.2e} pontos percentuais")


# ==============================================================================
# QUESTÃO 3: PONTO DE MELHOR RENDIMENTO (máximo de eta(Q) em [10, 65])
# ==============================================================================
def questao_3(coeficientes):
    """Razão áurea no rendimento; devolve a vazão de melhor rendimento (Q_BEP)."""
    titulo("QUESTÃO 3 - PONTO DE MELHOR RENDIMENTO (Razão Áurea)")

    vazao_bep, eta_bep, iteracoes, avaliacoes = razao_aurea_maximo(
        lambda vazao: rendimento(vazao, coeficientes), 10.0, 65.0, 1e-6, 200)

    escrever(f"Q_BEP (vazão de melhor rendimento): {vazao_bep:.6f} m3/h")
    escrever(f"Rendimento máximo:                  {eta_bep * 100:.6f} %")
    escrever(f"Iterações: {iteracoes} | Avaliações de eta: {avaliacoes}")
    return vazao_bep


# ==============================================================================
# QUESTÃO 4: FAIXA DE OPERAÇÃO ACEITÁVEL (raízes de eta(Q) - 0,60)
# ==============================================================================
def limite_da_faixa(coeficientes, extremo_inferior, extremo_superior):
    """Falsa posição em um intervalo, com a tabela de iterações; devolve (raiz, iterações)."""

    def excesso_de_rendimento(vazao):
        """f(Q) = eta(Q) - 0,60. A raiz é a vazão em que o rendimento vale 60 %."""
        return rendimento(vazao, coeficientes) - rendimento_minimo

    raiz, iteracoes, historico, convergiu = falsa_posicao(
        excesso_de_rendimento, extremo_inferior, extremo_superior)
    # Sem mudança de sinal no intervalo, o método nem começa
    if raiz is None:
        escrever(f"ERRO: não há mudança de sinal em [{extremo_inferior}, {extremo_superior}].")
        return None, 0

    escrever(f"  Intervalo [{extremo_inferior}, {extremo_superior}]")
    escrever(f"  {'k':>3} | {'Q_l':>10} | {'Q_u':>10} | {'Q_r':>12} | {'f(Q_r)':>12}")
    # Uma linha por iteração registrada no histórico
    for k, a, b, raiz_k, f_raiz in historico:
        escrever(f"  {k:3d} | {a:10.6f} | {b:10.6f} | {raiz_k:12.8f} | {f_raiz:12.4e}")
    # Parou pelo limite de iterações
    if not convergiu:
        escrever("AVISO: número máximo de iterações atingido sem convergir.")
    return raiz, iteracoes


def questao_4(coeficientes):
    """Faixa aceitável por falsa posição, conferida pelo Bairstow; devolve (Q_inf, Q_sup)."""
    titulo("QUESTÃO 4 - FAIXA DE OPERAÇÃO (Falsa Posição e Bairstow)")

    # --- (a) Falsa posição --------------------------------------------------------
    escrever("(a) Falsa posição - limite inferior da faixa:")
    vazao_inferior, it_inferior = limite_da_faixa(coeficientes, 20.0, 35.0)
    escrever("(a) Falsa posição - limite superior da faixa:")
    vazao_superior, it_superior = limite_da_faixa(coeficientes, 45.0, 65.0)
    # Sem os dois limites não há faixa para as questões seguintes
    if vazao_inferior is None or vazao_superior is None:
        sys.exit("Não foi possível determinar a faixa de operação. Programa encerrado.")
    escrever(f"Q_inf = {vazao_inferior:.4f} m3/h ({it_inferior} iterações) | "
             f"Q_sup = {vazao_superior:.4f} m3/h ({it_superior} iterações)")

    # --- (b) Bairstow ---------------------------------------------------------------
    # Polinômio P(Q) = eta(Q) - 0,60 = a3*Q^3 + a2*Q^2 + a1*Q + (a0 - 0,60).
    # ATENÇÃO: os coeficientes estão na ordem [a3, a2, a1, a0], mas o Bairstow quer o
    # termo independente PRIMEIRO. Por isso a lista abaixo inverte a ordem.
    coeficientes_polinomio = [coeficientes[3] - rendimento_minimo, coeficientes[2],
                              coeficientes[1], coeficientes[0]]

    # Falha do Bairstow: encerra com a mensagem levantada pelo método
    try:
        raizes, it_bairstow = bairstow(coeficientes_polinomio, 0.1, 0.1)
    except ArithmeticError as erro:
        sys.exit(str(erro))
    raizes.sort(key=lambda z: z.real)    # organiza da menor para a maior raiz

    escrever(f"\n(b) Bairstow (r0 = s0 = 0,1) - {it_bairstow} iterações. "
             "Raízes de P(Q) = eta(Q) - 0,60:")
    # Classifica cada raiz pelo sentido físico
    for z in raizes:
        # Parte imaginária desprezível: raiz real
        if abs(z.imag) < 1e-9:
            # Só vazão positiva tem sentido físico
            if z.real > 0:
                situacao = "real e positiva -> fisicamente admissível"
            else:
                situacao = "real e NEGATIVA -> sem sentido físico (vazão não pode ser negativa)"
            escrever(f"  Q = {z.real:10.4f} m3/h  ({situacao})")
        else:
            escrever(f"  Q = {z.real:.4f} {z.imag:+.4f}i  (complexa -> sem sentido físico)")
    escrever(f"A faixa aceitável é, portanto, [{vazao_inferior:.2f}; {vazao_superior:.2f}] m3/h.")
    return vazao_inferior, vazao_superior


# ==============================================================================
# QUESTÃO 5: PONTO DE OPERAÇÃO DA INSTALAÇÃO (raiz de Hb(Q) - Hs(Q) com H0 = 25 m)
# ==============================================================================
def questao_5(coeficientes, vazao_inferior, vazao_superior, vazao_bep):
    """Ponto de operação por Newton-Raphson e secante e sua posição na faixa."""
    titulo("QUESTÃO 5 - PONTO DE OPERAÇÃO (Newton-Raphson e Secante)")

    escrever("(a) Newton-Raphson (Q0 = 30):")
    vazao_newton, it_newton, historico, convergiu = newton_raphson(
        residuo_operacao, derivada_residuo_operacao, 30.0)
    escrever_tabela_iteracoes(historico)
    # Parou pelo limite de iterações
    if not convergiu:
        escrever("AVISO: Newton não convergiu no máximo de iterações.")

    escrever("(b) Secante (Q0 = 30, Q1 = 40):")
    vazao_secante, it_secante, historico, convergiu = secante(residuo_operacao, 30.0, 40.0)
    escrever_tabela_iteracoes(historico)
    # Parou pelo limite de iterações
    if not convergiu:
        escrever("AVISO: secante não convergiu no máximo de iterações.")

    escrever(f"\nNewton-Raphson: Q_op = {vazao_newton:.8f} m3/h em {it_newton} iterações")
    escrever(f"Secante:        Q_op = {vazao_secante:.8f} m3/h em {it_secante} iterações")
    escrever(f"Diferença entre os dois métodos: {abs(vazao_newton - vazao_secante):.2e} m3/h")

    vazao_operacao = vazao_newton   # usamos o resultado do Newton daqui para frente
    escrever(f"\nVazão de operação (Q_op): {vazao_operacao:.4f} m3/h")
    escrever(f"Altura de operação (H):   {altura_bomba(vazao_operacao):.4f} m")
    escrever(f"Rendimento eta(Q_op):     {rendimento(vazao_operacao, coeficientes) * 100:.2f} %")
    escrever(f"Consumo e(Q_op):          {consumo_especifico(vazao_operacao, coeficientes):.6f} kWh/m3")

    # Q_op dentro ou fora da faixa aceitável da Questão 4
    if vazao_inferior <= vazao_operacao <= vazao_superior:
        escrever("-> Q_op está DENTRO da faixa aceitável.")
    else:
        escrever("-> Q_op está FORA da faixa aceitável.")

    # Posição de Q_op em relação a Q_BEP (o programa decide, não há texto fixo)
    if vazao_operacao > vazao_bep:
        lado = "à direita"
    else:
        lado = "à esquerda"
    escrever(f"-> Q_op está {abs(vazao_operacao - vazao_bep):.2f} m3/h {lado} de Q_BEP.")


# ==============================================================================
# QUESTÃO 6: CONSUMO ESPECÍFICO MÍNIMO E ESTUDO PARAMÉTRICO EM H0
# ==============================================================================
def minimo_do_consumo(coeficientes, desnivel):
    """Interpolação quadrática no consumo e(Q) com tripla (20, 40, 60) para um H0."""
    return interpolacao_quadratica(
        lambda vazao: consumo_especifico(vazao, coeficientes, desnivel), 20.0, 40.0, 60.0)


def questao_6(coeficientes, vazao_inferior, vazao_superior, vazao_bep):
    """Consumo mínimo com H0 = 25 m e tabela para vários H0, com os comentários pedidos."""
    titulo("QUESTÃO 6 - CONSUMO MÍNIMO (Interpolação Quadrática) E ESTUDO EM H0")

    # --- (a) H0 = 25 m --------------------------------------------------------------
    escrever("(a) H0 = 25 m, tripla inicial (20, 40, 60):")
    # Tripla que não prende o mínimo: mostra o motivo e encerra
    try:
        vazao_minima, consumo_minimo, iteracoes, avaliacoes, protecoes = \
            minimo_do_consumo(coeficientes, 25.0)
    except ValueError as erro:
        escrever(str(erro))
        sys.exit("Escolha outra tripla inicial. Programa encerrado.")
    escrever(f"  Q* = {vazao_minima:.6f} m3/h | e(Q*) = {consumo_minimo:.6f} kWh/m3")
    escrever(f"  Iterações: {iteracoes} | Avaliações de e: {avaliacoes} | "
             f"Proteções acionadas: {protecoes}")

    # --- (b) Tabela paramétrica -------------------------------------------------------
    resultados_tabela = []
    # Repete o ponto de operação e o consumo mínimo para cada desnível H0
    for desnivel in desniveis_estudados:
        vazao_op, _, _, convergiu = newton_raphson(
            lambda vazao: residuo_operacao(vazao, desnivel), derivada_residuo_operacao, 30.0)
        # Parou pelo limite de iterações
        if not convergiu:
            escrever("AVISO: Newton não convergiu no máximo de iterações.")
        # Tripla que não prende o mínimo para este H0: mostra o motivo e encerra
        try:
            vazao_minima, consumo_minimo, _, _, _ = minimo_do_consumo(coeficientes, desnivel)
        except ValueError as erro:
            escrever(str(erro))
            sys.exit(f"Tripla inválida para H0 = {desnivel}. Programa encerrado.")
        resultados_tabela.append((desnivel, vazao_op, rendimento(vazao_op, coeficientes) * 100,
                                  vazao_minima, consumo_minimo))

    escrever("\n(b) Tabela paramétrica:")
    escrever(f"| {'H0 (m)':^6} | {'Q_op (m3/h)':^12} | {'eta(Q_op) (%)':^13} | "
             f"{'Q* (m3/h)':^10} | {'e(Q*) (kWh/m3)':^15} |")
    escrever("-" * 71)
    # Uma linha da tabela por valor de H0
    for desnivel, vazao_op, eta_op, vazao_minima, consumo_minimo in resultados_tabela:
        escrever(f"| {desnivel:^6.0f} | {vazao_op:^12.4f} | {eta_op:^13.2f} | "
                 f"{vazao_minima:^10.4f} | {consumo_minimo:^15.6f} |")
    escrever("-" * 71)

    # --- Comentários pedidos: as respostas saem dos CÁLCULOS, não de texto fixo ------
    escrever("\nComentário 1 - Q* é maior ou menor que Q_BEP?")
    # Compara Q* com Q_BEP para cada H0
    for desnivel, _, _, vazao_minima, _ in resultados_tabela:
        # Q* à esquerda do ponto de melhor rendimento
        if vazao_minima < vazao_bep:
            relacao = "MENOR"
        else:
            relacao = "MAIOR"
        escrever(f"  H0 = {desnivel:.0f} m: Q* = {vazao_minima:.2f} é {relacao} "
                 f"que Q_BEP = {vazao_bep:.2f}")
    # Explicação: Hs cresce com Q. Minimizar Hs/eta pede um ponto onde eta ainda está
    # subindo (derivada positiva), isto é, à ESQUERDA do máximo de eta (Q_BEP).

    escrever("\nComentário 2 - Para quais H0 o ponto de operação cai fora da faixa aceitável?")
    # Lista os H0 cujo ponto de operação sai da faixa da Questão 4
    for desnivel, vazao_op, eta_op, _, _ in resultados_tabela:
        # Fora da faixa: abaixo de Q_inf ou acima de Q_sup
        if vazao_op < vazao_inferior or vazao_op > vazao_superior:
            escrever(f"  H0 = {desnivel:.0f} m: Q_op = {vazao_op:.2f} m3/h está FORA de "
                     f"[{vazao_inferior:.2f}; {vazao_superior:.2f}] (eta = {eta_op:.2f} %)")


def main():
    """Resolve as seis questões em ordem e grava outputs/resultados.txt."""
    os.makedirs(pasta_saidas, exist_ok=True)
    coeficientes = questao_1()
    questao_2(coeficientes)
    vazao_bep = questao_3(coeficientes)
    vazao_inferior, vazao_superior = questao_4(coeficientes)
    questao_5(coeficientes, vazao_inferior, vazao_superior, vazao_bep)
    questao_6(coeficientes, vazao_inferior, vazao_superior, vazao_bep)

    with open(os.path.join(pasta_saidas, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write("\n".join(linhas_relatorio) + "\n")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
