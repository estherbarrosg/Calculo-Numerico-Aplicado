"""
operacoes_vetoriais.py

Operações básicas com vetores representados por listas de float. O enunciado permite
bibliotecas para vetores, mas estas contas são simples e o resto do repositório usa
listas, então não há necessidade de numpy aqui.

Funções para uso externo:
    produto_escalar(u, v)   soma de u_i v_i
    norma_euclidiana(u)     raiz quadrada de u . u
"""

import math  # sqrt


def produto_escalar(u, v):
    """Produto escalar u . v de dois vetores de mesmo tamanho."""
    # O produto escalar só existe para vetores do mesmo tamanho
    if len(u) != len(v):
        raise ValueError("Os vetores devem ter o mesmo tamanho.")
    return sum(ui * vi for ui, vi in zip(u, v))


def norma_euclidiana(u):
    """Norma euclidiana (norma 2) de um vetor."""
    return math.sqrt(produto_escalar(u, u))
