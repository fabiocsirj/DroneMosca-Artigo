"""Leitura calibrada da soma vetorial, igual para A, B e D (config/interface_soma.yaml -> etapa2).

  um_ganho    v = g·z                                1 parâmetro real (regra dos PRs #76 e #83)
  calibrada   v = m1·z + m2·conj(z) + Σ_p o_p·R_p     12 parâmetros reais: matriz 2×2 do fasor e um vetor por população de PFN

z = fasor do hΔB; R_p = taxa média de cada população de PFN (PFNd e PFNv de cada lado). Tudo sai do estado da rede: a leitura não recebe rumo,
velocidade nem posição. Os R_p quase não dependem do rumo, então o termo o_p só remove o deslocamento fixo; não faz a conta do vetor.
"""
import numpy as np

import interface_soma as I

POPULACOES = [("PFNd", "right"), ("PFNd", "left"), ("PFNv", "right"), ("PFNv", "left")]


class RedeLida(I.Rede):
    """Rede cuja saída complexa já é a velocidade estimada no mundo [m/s]."""

    def __init__(self, circ, p: dict, cfg: dict, alvo: str, coef: np.ndarray | None = None):
        super().__init__(circ, p, cfg, alvo)
        t, s = circ.neuronios["tipo"].to_numpy(), circ.neuronios["side"].astype(str).to_numpy()
        self.pops = [np.flatnonzero((t == a) & (s == b)) for a, b in POPULACOES]
        self.idx_h, self.Lh = self.idx, self.L
        self.coef = None
        if coef is not None:
            self.aplicar(coef)

    def atributos(self, r: np.ndarray) -> np.ndarray:
        """[6, lote]: Re z, Im z e as quatro taxas médias."""
        return np.concatenate([(self.Lh @ r[self.idx_h])[1:], np.stack([r[p].mean(axis=0) for p in self.pops])])

    def aplicar(self, coef: np.ndarray) -> None:
        """coef [2, 6]: velocidade (x, y) = coef @ atributos. Vira uma única matriz de leitura sobre hΔB e PFN."""
        self.coef = np.asarray(coef, float)
        self.idx = np.concatenate([self.idx_h, *self.pops])
        ident = np.zeros((6, len(self.idx)))
        ident[:2, :len(self.idx_h)] = self.Lh[1:]
        j = len(self.idx_h)
        for k, p in enumerate(self.pops):
            ident[2 + k, j:j + len(p)] = 1 / len(p)
            j += len(p)
        self.L = np.concatenate([np.zeros((1, len(self.idx))), self.coef @ ident])


def ajustar(tipo: str, F: np.ndarray, v: np.ndarray, peso: np.ndarray) -> np.ndarray:
    """Mínimos quadrados ponderados; F [6, n], v complexo [m/s]. Devolve coef [2, 6]."""
    if tipo == "um_ganho":
        z = F[0] + 1j * F[1]
        g = float(np.real(np.vdot(z * peso, v)) / np.real(np.vdot(z * peso, z)))
        return np.hstack([g * np.eye(2), np.zeros((2, 4))])
    if tipo != "calibrada":
        raise ValueError(tipo)
    w = np.sqrt(peso)
    esc = np.maximum(np.abs(F).max(axis=1), 1e-12)
    x, *_ = np.linalg.lstsq((F / esc[:, None] * w).T, (np.stack([v.real, v.imag]) * w).T, rcond=1e-10)
    return x.T / esc
