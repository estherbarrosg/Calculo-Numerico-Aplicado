"""
graficos.py

Gera as figuras do PPC2 e salva em outputs/:
    fractal_apc2.png            : fractal de Bairstow (iterações) do polinômio da APC2,
                                  (r0, s0) em [-3, 3]^2, como no enunciado
    fractal_7a_ordem.png        : o mesmo para o polinômio de 7a ordem (regiões pretas: sem convergência)
    fatores_janela_ampla.png    : a que fator quadrático da APC2 converge cada (r0, s0), em janela maior
    convergencia_newton.png     : erro por iteração para vários (r0, s0) (convergência quadrática)
    autovalores_plano.png       : autovalores do sistema no plano complexo

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta PPC_02_Bairstow_Fractal):
    python graficos.py
"""

import os

import matplotlib
matplotlib.use("Agg")   # gera arquivos sem abrir janela (funciona em qualquer máquina)
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

# A configuração e as funções de cálculo vêm do main.py, para que os gráficos
# usem exatamente os mesmos dados do relatório.
from main import (
    chute_padrao, tolerancia, max_iteracoes, max_iteracoes_fractal, limite_plano,
    distancia_classificacao, calcular_mapas, fatores_de_referencia_apc2,
)
from metodo_bairstow import bairstow, encontrar_fator_quadratico
from fractal_bairstow import classificar_fatores
from problema_vibracao import coeficientes_apc2

# Cores em ordem fixa (paleta categórica)
CORES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#6a4ce2"]
ESPESSURA_LINHA = 2.0
chutes_historico = [(1.0, 1.0), (3.0, 3.0), (-3.0, 3.0), (-4.0, -20.0), (-8.0, -30.0)]


def salvar(figura, pasta_de_saida, nome_arquivo):
    """Ajusta o layout e grava a figura em outputs/."""
    figura.tight_layout()
    figura.savefig(os.path.join(pasta_de_saida, nome_arquivo), dpi=150)
    plt.close(figura)


def figura_fractal(mapa, titulo, nome_arquivo, pasta_de_saida):
    """
    Mapa de cores do número de iterações. Pontos que não convergem valem
    max_iteracoes + 1, acima do limite da escala, e saem pretos.
    """
    valores_r, valores_s, mapa_iteracoes, _ = mapa
    mapa_de_cores = plt.get_cmap("viridis").copy()
    mapa_de_cores.set_over("black")
    # A escala vai até o maior número de iterações que convergiu; assim, um polinômio que
    # converge sempre em poucas iterações (APC2) ainda mostra estrutura. O limite
    # max_iteracoes_fractal + 1, que marca a falha, fica sempre acima da escala (preto).
    maior_convergido = max(valor for linha in mapa_iteracoes for valor in linha
                           if valor <= max_iteracoes_fractal)
    figura, ax = plt.subplots(figsize=(7.2, 6.0))
    imagem = ax.imshow(mapa_iteracoes, origin="lower", cmap=mapa_de_cores, vmin=1, vmax=maior_convergido,
                       extent=[valores_r[0], valores_r[-1], valores_s[0], valores_s[-1]], aspect="auto")
    barra = figura.colorbar(imagem, ax=ax, extend="max")
    barra.set_label("iterações até convergir (preto = não convergiu)")
    ax.set_xlabel(r"$r_0$")
    ax.set_ylabel(r"$s_0$")
    ax.set_title(titulo)
    salvar(figura, pasta_de_saida, nome_arquivo)


def figura_fatores(mapa, pasta_de_saida):
    """Mapa categórico: para qual fator quadrático da APC2 cada (r0, s0) converge."""
    valores_r, valores_s, _, mapa_fatores = mapa
    referencia = fatores_de_referencia_apc2()
    classes = classificar_fatores(mapa_fatores, referencia, distancia_classificacao)
    # classe 0 = preto (sem convergência); 1 e 2 = cores categóricas, na ordem fixa da paleta
    mapa_de_cores = ListedColormap(["black", CORES[0], CORES[1]])
    figura, ax = plt.subplots(figsize=(7.2, 6.0))
    ax.imshow(classes, origin="lower", cmap=mapa_de_cores, vmin=0, vmax=2, interpolation="nearest",
              extent=[valores_r[0], valores_r[-1], valores_s[0], valores_s[-1]], aspect="auto")
    rotulos = []
    # Marca cada fator de referência no plano e cria a legenda com a cor dele
    for k, (r_ref, s_ref) in enumerate(referencia):
        ax.plot(r_ref, s_ref, "o", color="white", markeredgecolor="black", markersize=9, markeredgewidth=1.5)
        rotulos.append(Patch(color=CORES[k], label=f"fator {k + 1}: $(r, s)$ = ({r_ref:.3f}, {s_ref:.3f})"))
    rotulos.append(Patch(color="black", label="não convergiu"))
    ax.legend(handles=rotulos, loc="upper left")
    ax.set_xlabel(r"$r_0$")
    ax.set_ylabel(r"$s_0$")
    ax.set_title("Fator quadrático encontrado (APC2); círculos = fatores exatos")
    salvar(figura, pasta_de_saida, "fatores_janela_ampla.png")


def figura_convergencia(pasta_de_saida):
    """Erro e_k = max(|r_k - r*|, |s_k - s*|) por iteração, em escala logarítmica."""
    figura, ax = plt.subplots(figsize=(7.5, 4.8))
    # Uma curva de convergência por chute inicial
    for cor, (r0, s0) in zip(CORES, chutes_historico):
        r_final, s_final, _, _, _, historico = encontrar_fator_quadratico(
            coeficientes_apc2, r0, s0, tolerancia, max_iteracoes)
        iteracoes = []
        erros = []
        # Erro de cada iteração em relação ao fator final
        for iteracao, r, s, _, _ in historico:
            erro = max(abs(r - r_final), abs(s - s_final))
            if erro > 0.0:   # erro exatamente nulo não aparece em escala log
                iteracoes.append(iteracao)
                erros.append(erro)
        ax.semilogy(iteracoes, erros, "o-", color=cor, linewidth=ESPESSURA_LINHA, markersize=6,
                    label=f"$(r_0, s_0)$ = ({r0:g}, {s0:g})")
    ax.set_xlabel("iteração $k$")
    ax.set_ylabel(r"erro $\max(|r_k - r^*|,\, |s_k - s^*|)$")
    ax.set_title("Convergência do método de Newton dentro do Bairstow (APC2)")
    ax.grid(alpha=0.3, which="both")
    ax.legend()
    salvar(figura, pasta_de_saida, "convergencia_newton.png")


def figura_autovalores(pasta_de_saida):
    """Autovalores do sistema no plano complexo, com a região instável sombreada."""
    raizes, _, _ = bairstow(coeficientes_apc2, *chute_padrao, tolerancia, max_iteracoes)
    figura, ax = plt.subplots(figsize=(7.2, 5.2))
    ax.axvspan(0.0, 1.0, color="#ec4647", alpha=0.12)
    ax.axvline(0.0, color="black", linewidth=1.0)
    ax.text(0.5, 0.0, "instável\n(Re λ > 0)", ha="center", va="center", color="#8a1c1d")
    ax.axhline(0.0, color="gray", linewidth=0.8)
    modos = sorted([raiz for raiz in raizes if raiz.imag > 0.0], key=abs)
    # Um marcador por modo de vibração
    for numero, (cor, raiz) in enumerate(zip(CORES, modos), start=1):
        # nas duas raízes do par conjugado (parte imaginária positiva e negativa)
        for sinal in (1, -1):
            ax.plot(raiz.real, sinal * raiz.imag, "o", color=cor, markersize=10,
                    label=f"modo {numero}" if sinal == 1 else None)
        ax.annotate(f"{raiz.real:.3f} ± {raiz.imag:.3f}i", (raiz.real, raiz.imag),
                    textcoords="offset points", xytext=(10, 8))
    ax.set_xlim(-6.0, 1.0)
    ax.set_ylim(-5.5, 5.5)
    ax.set_xlabel(r"parte real $\alpha$ (taxa de decaimento)")
    ax.set_ylabel(r"parte imaginária $\beta$ (frequência amortecida)")
    ax.set_title("Autovalores do sistema massa-mola-amortecedor (APC2)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower left")
    salvar(figura, pasta_de_saida, "autovalores_plano.png")


def main():
    """Gera as figuras."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)
    mapa_apc2, mapa_7a_ordem, mapa_ampla = calcular_mapas()
    janela = f"$r_0, s_0 \\in [{limite_plano[0]:g}, {limite_plano[1]:g}]$"
    figura_fractal(mapa_apc2, f"Fractal de Bairstow, polinômio da APC2 (grau 4)\n{janela}",
                   "fractal_apc2.png", pasta_de_saida)
    figura_fractal(mapa_7a_ordem, f"Fractal de Bairstow, polinômio de 7a ordem\n{janela}",
                   "fractal_7a_ordem.png", pasta_de_saida)
    figura_fatores(mapa_ampla, pasta_de_saida)
    figura_convergencia(pasta_de_saida)
    figura_autovalores(pasta_de_saida)


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
