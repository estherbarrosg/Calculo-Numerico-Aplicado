"""
algoritmo_thomas.py

Algoritmo de Thomas: decomposição L.U e solução de sistemas lineares
TRIDIAGONAIS [A]{x} = {r} com custo proporcional a n (em vez de n^3).

Notação (a do enunciado): e = diagonal inferior, f = diagonal principal,
g = diagonal superior, todas com n posições (e[0] e g[n-1] não são usados):

    | f0  g0                  |
    | e1  f1  g1              |
    |     e2  f2  g2          |
    |         ...  ...  ...   |
    |              e_{n-1} f_{n-1} |

Quando a matriz não muda de um passo de tempo para o seguinte, a decomposição
L.U é feita uma única vez (thomas_fatorar) e, a cada passo, só se repetem as
substituições progressiva e regressiva (thomas_resolver). É o caso do PPC3.

A função é genérica: serve para qualquer sistema tridiagonal. Nada aqui
depende do problema físico.

Funções para uso externo:
    thomas_fatorar(e, f, g)          decomposição L.U
    thomas_resolver(e_lu, f_lu, g, r) substituições progressiva e regressiva
"""


def thomas_fatorar(e, f, g):
    """
    Decomposição L.U de uma matriz tridiagonal.

    Para k = 1, ..., n-1:   e[k] <- e[k] / f[k-1]   (fator de [L])
                            f[k] <- f[k] - e[k] * g[k-1]   (diagonal de [U])

    Entradas:
        e, f, g : diagonais inferior, principal e superior (n posições cada)

    Saídas:
        e_lu : fatores de [L] (diagonal inferior; a diagonal principal de [L] vale 1)
        f_lu : diagonal principal de [U]
    Os vetores de entrada não são alterados.

    Lança ValueError se os vetores têm tamanhos diferentes e ZeroDivisionError se
    aparece pivô nulo (sem pivoteamento, o algoritmo não segue nesse caso).
    """
    n = len(f)
    # As três diagonais precisam ter o mesmo tamanho
    if len(e) != n or len(g) != n:
        raise ValueError("e, f e g devem ter o mesmo tamanho.")

    e_lu = e[:]   # cópias, para não alterar os dados de quem chamou a função
    f_lu = f[:]
    # Fatoração LU tridiagonal: elimina a subdiagonal linha a linha
    for k in range(1, n):
        # Pivô nulo: a divisão seguinte seria impossível
        if f_lu[k - 1] == 0.0:
            raise ZeroDivisionError(f"Pivô nulo na linha {k - 1}.")
        e_lu[k] = e_lu[k] / f_lu[k - 1]
        f_lu[k] = f_lu[k] - e_lu[k] * g[k - 1]
    # O último pivô também não pode ser nulo (matriz singular)
    if f_lu[n - 1] == 0.0:
        raise ZeroDivisionError("Pivô nulo na última linha: matriz singular.")
    return e_lu, f_lu


def thomas_resolver(e_lu, f_lu, g, r):
    """
    Resolve [L][U]{x} = {r}, com [L] e [U] vindos de thomas_fatorar.

    Substituição progressiva, [L]{d} = {r}:  d[k] = r[k] - e_lu[k] * d[k-1]
    Substituição regressiva,  [U]{x} = {d}:  x[n-1] = d[n-1] / f_lu[n-1]
                                             x[k] = (d[k] - g[k] * x[k+1]) / f_lu[k]

    Entradas:
        e_lu, f_lu : resultado de thomas_fatorar
        g          : diagonal superior original
        r          : termos independentes (não é alterado)

    Saída:
        x : solução do sistema
    """
    n = len(f_lu)
    # O lado direito precisa ter o tamanho da matriz
    if len(r) != n:
        raise ValueError("O vetor r deve ter o mesmo tamanho da matriz.")

    d = r[:]
    x = [0.0] * n
    # Substituição progressiva com L: aplica ao vetor r a mesma eliminação feita na matriz
    for k in range(1, n):
        d[k] = d[k] - e_lu[k] * d[k - 1]

    x[n - 1] = d[n - 1] / f_lu[n - 1]
    # Substituição regressiva com U: da penúltima linha até a primeira
    for k in range(n - 2, -1, -1):
        x[k] = (d[k] - g[k] * x[k + 1]) / f_lu[k]
    return x
