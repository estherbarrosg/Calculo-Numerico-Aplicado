"""
graficos.py

Gera as figuras do PPC4 e salva em outputs/:
    J_caso_base.png               J e ||grad J|| por iteração, caso base (item 10)
    historico_J.png               J e ||grad J|| por iteração para cada lambda (item 11c)
    perfis_temperatura.png        T_i obtidas e T_d ao longo da barra (item 11a)
    potencias.png                 Q_i em função de x_i (item 11b)
    acoplamento_entre_volumes.png resposta da barra a um só aquecedor (item 12.1)

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta PPC_04_Aclive_Maximo_Barra):
    python graficos.py
"""

import os

import matplotlib
matplotlib.use("Agg")   # gera arquivos sem abrir janela (funciona em qualquer máquina)
import matplotlib.pyplot as plt

# Os cálculos vêm do main.py, para que os gráficos usem exatamente os dados do relatório.
from main import resolver_todos_os_pesos, analise_acoplamento, volume_aquecido_no_acoplamento
from modelo_termico import preparar_sistema
from problema_barra import (
    peso_base, tolerancia_gradiente, posicoes_dos_centros, temperatura_desejada,
    temperatura_ambiente, largura_volume,
)

# Uma cor por valor de lambda, na mesma ordem em todas as figuras (a cor segue o lambda)
CORES = ["#257de0", "#f47230", "#00b894"]
ESPESSURA_LINHA = 2.0


def salvar(figura, pasta_de_saida, nome_arquivo):
    """Ajusta o layout e grava a figura em outputs/."""
    figura.tight_layout()
    figura.savefig(os.path.join(pasta_de_saida, nome_arquivo), dpi=150)
    plt.close(figura)


def figura_caso_base(resultados, pasta_de_saida):
    """J (esquerda) e norma do gradiente (direita) por iteração, só para o lambda base."""
    resultado = next(r for r in resultados if r["peso_lambda"] == peso_base)
    figura, (ax_j, ax_g) = plt.subplots(1, 2, figsize=(11, 4.2))

    ax_j.semilogy(resultado["historico_j"], color=CORES[1], linewidth=ESPESSURA_LINHA, label="$J(Q)$")
    ax_j.set_xlabel("iteração")
    ax_j.set_ylabel("$J(Q)$ (adimensional)")
    ax_j.set_title(f"Função objetivo, caso base ($\\lambda$ = {peso_base:g})")
    ax_j.grid(True, which="both", alpha=0.3)
    ax_j.legend()

    ax_g.semilogy(resultado["historico_norma_gradiente"], color=CORES[1], linewidth=ESPESSURA_LINHA,
                  label="$\\|\\nabla J\\|_2$")
    ax_g.axhline(tolerancia_gradiente, color="gray", linestyle="--", linewidth=1.5, label="tolerância")
    ax_g.set_xlabel("iteração")
    ax_g.set_ylabel("$\\|\\nabla J\\|_2$")
    ax_g.set_title("Norma do gradiente (critério de parada)")
    ax_g.grid(True, which="both", alpha=0.3)
    ax_g.legend()
    salvar(figura, pasta_de_saida, "J_caso_base.png")


def figura_historico(resultados, pasta_de_saida):
    """J (esquerda) e norma do gradiente (direita) por iteração, para cada lambda."""
    figura, (ax_j, ax_g) = plt.subplots(1, 2, figsize=(11, 4.2))
    # Uma curva de J e da norma do gradiente por valor de lambda
    for cor, resultado in zip(CORES, resultados):
        rotulo = f"$\\lambda$ = {resultado['peso_lambda']:g} ({resultado['iteracoes']} it.)"
        ax_j.semilogy(resultado["historico_j"], color=cor, linewidth=ESPESSURA_LINHA, label=rotulo)
        ax_g.semilogy(resultado["historico_norma_gradiente"], color=cor, linewidth=ESPESSURA_LINHA, label=rotulo)
    ax_j.set_xlabel("iteração")
    ax_j.set_ylabel("$J(Q)$ (adimensional)")
    ax_j.set_title("Histórico da função objetivo")
    ax_j.grid(True, which="both", alpha=0.3)
    ax_j.legend()
    ax_g.axhline(tolerancia_gradiente, color="gray", linestyle="--", linewidth=1.5, label="tolerância")
    ax_g.set_xlabel("iteração")
    ax_g.set_ylabel("$\\|\\nabla J\\|_2$")
    ax_g.set_title("Norma do gradiente")
    ax_g.grid(True, which="both", alpha=0.3)
    ax_g.legend()
    salvar(figura, pasta_de_saida, "historico_J.png")


def figura_perfis(resultados, pasta_de_saida):
    """Temperaturas obtidas para cada lambda e o perfil desejado."""
    figura, ax = plt.subplots(figsize=(7.5, 4.8))
    ax.plot(posicoes_dos_centros, temperatura_desejada, "--", color="black", linewidth=ESPESSURA_LINHA,
            label="desejado $T_d$")
    # Um perfil de temperatura por valor de lambda
    for cor, resultado in zip(CORES, resultados):
        ax.plot(posicoes_dos_centros, resultado["temperaturas"], "o-", color=cor, linewidth=ESPESSURA_LINHA,
                markersize=4, label=f"$T_i$, $\\lambda$ = {resultado['peso_lambda']:g}")
    ax.axhline(temperatura_ambiente, color="gray", linewidth=1.0)
    ax.set_xlabel("posição $x$ [m]")
    ax.set_ylabel("temperatura [°C]")
    ax.set_title("Perfis de temperatura ao longo da barra")
    ax.grid(True, alpha=0.3)
    ax.legend()
    salvar(figura, pasta_de_saida, "perfis_temperatura.png")


def figura_potencias(resultados, pasta_de_saida):
    """Potências ótimas para cada lambda (valores negativos = resfriamento)."""
    figura, ax = plt.subplots(figsize=(7.5, 4.8))
    # Um perfil de potências por valor de lambda
    for cor, resultado in zip(CORES, resultados):
        ax.plot(posicoes_dos_centros, resultado["potencias"], "o-", color=cor, linewidth=ESPESSURA_LINHA,
                markersize=4, label=f"$\\lambda$ = {resultado['peso_lambda']:g}")
    ax.axhline(0.0, color="gray", linewidth=1.0)
    ax.set_xlabel("posição $x$ [m]")
    ax.set_ylabel("potência $Q_i$ [W]")
    ax.set_title("Potências ótimas ao longo da barra (abaixo de zero: resfriamento)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    salvar(figura, pasta_de_saida, "potencias.png")


def figura_acoplamento(aquecimento, pasta_de_saida):
    """Aquecimento de cada volume quando só o aquecedor central está ligado (1 W)."""
    figura, ax = plt.subplots(figsize=(7.5, 4.4))
    ax.bar(posicoes_dos_centros, aquecimento, width=0.8 * largura_volume, color=CORES[0])
    indice = volume_aquecido_no_acoplamento
    ax.annotate(f"aquecedor {indice + 1} ligado (1 W)", xy=(posicoes_dos_centros[indice], aquecimento[indice]),
                xytext=(posicoes_dos_centros[indice] + 0.04, aquecimento[indice] * 0.95), fontsize=10,
                arrowprops={"arrowstyle": "->", "color": "gray"})
    ax.set_xlabel("posição $x$ [m]")
    ax.set_ylabel("$T_i - T_\\infty$ [K]")
    ax.set_title("Resposta de todos os volumes a um só aquecedor")
    ax.grid(True, axis="y", alpha=0.3)
    salvar(figura, pasta_de_saida, "acoplamento_entre_volumes.png")


def main():
    """Gera todas as figuras."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    sistema = preparar_sistema()
    resultados = resolver_todos_os_pesos(sistema)
    _, aquecimento = analise_acoplamento(sistema)

    figura_caso_base(resultados, pasta_de_saida)
    figura_historico(resultados, pasta_de_saida)
    figura_perfis(resultados, pasta_de_saida)
    figura_potencias(resultados, pasta_de_saida)
    figura_acoplamento(aquecimento, pasta_de_saida)


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
