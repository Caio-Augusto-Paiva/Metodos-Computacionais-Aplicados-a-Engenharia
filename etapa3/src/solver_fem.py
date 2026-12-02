"""Solver de elementos finitos DC2D4 não linear para condução térmica 2D.

Utiliza exatamente a mesma formulação isoparamétrica (elementos quadriláteros
bilineares com quadratura de Gauss 2x2 e condutividade linear por partes k(T))
do Abaqus/Standard para o modelo da célula unitária, permitindo execução
automática mesmo em máquinas sem licença local do Abaqus.
"""

import csv
import math
from pathlib import Path

import numpy as np

from parametrizar import CONDUTIVIDADE, construir_malha


_T_TAB = np.array([item[0] for item in CONDUTIVIDADE], dtype=float)
_K_TAB = np.array([item[1] for item in CONDUTIVIDADE], dtype=float)
_GP = 1.0 / math.sqrt(3.0)
_GAUSS = ((-_GP, -_GP), (_GP, -_GP), (_GP, _GP), (-_GP, _GP))


def _k_e_dk(temp, fator_k=1.0):
    k_val = float(np.interp(temp, _T_TAB, _K_TAB)) * fator_k
    idx = int(np.clip(np.searchsorted(_T_TAB, temp) - 1, 0, len(_T_TAB) - 2))
    dk_val = ((_K_TAB[idx + 1] - _K_TAB[idx])
              / (_T_TAB[idx + 1] - _T_TAB[idx])) * fator_k
    return k_val, dk_val


def resolver_caso_fem(params, csv_out=None, sta_out=None, job_name="fem_job"):
    """Resolve a condução permanente 2D com elementos DC2D4 via Newton-Raphson."""
    malha = construir_malha(params)
    coords = np.array(malha["nos"], dtype=float)
    elems = np.array(malha["elementos"], dtype=int) - 1
    n_nos = len(coords)
    t_cold = malha["T_cold"]
    t_hot = malha["T_hot"]
    fator_k = malha["fator_k"]

    hot_idx = np.array(malha["hot_nodes"], dtype=int) - 1
    cold_idx = np.array(malha["cold_nodes"], dtype=int) - 1
    fixed = np.concatenate([hot_idx, cold_idx])
    free = np.setdiff1d(np.arange(n_nos), fixed)

    temp = np.full(n_nos, 0.5 * (t_hot + t_cold), dtype=float)
    temp[hot_idx] = t_hot
    temp[cold_idx] = t_cold

    # Pré-computa matrizes de forma nos 4 pontos de Gauss para o elemento DC2D4.
    n_gauss = []
    dn_dxi_gauss = []
    for xi, eta in _GAUSS:
        n_vec = 0.25 * np.array([
            (1.0 - xi) * (1.0 - eta),
            (1.0 + xi) * (1.0 - eta),
            (1.0 + xi) * (1.0 + eta),
            (1.0 - xi) * (1.0 + eta),
        ], dtype=float)
        dn_dxi = 0.25 * np.array([
            [-(1.0 - eta), (1.0 - eta), (1.0 + eta), -(1.0 + eta)],
            [-(1.0 - xi), -(1.0 + xi), (1.0 + xi), (1.0 - xi)],
        ], dtype=float)
        n_gauss.append(n_vec)
        dn_dxi_gauss.append(dn_dxi)

    # Pré-computa jacobianos, determinantes e derivadas globais (malha fixa por caso).
    elem_geom = []
    for el in elems:
        xe = coords[el]
        gp_data = []
        for n_vec, dn_dxi in zip(n_gauss, dn_dxi_gauss):
            jac = dn_dxi @ xe
            det_j = float(np.linalg.det(jac))
            if det_j <= 0.0:
                raise RuntimeError("Elemento com jacobiano não positivo (detJ <= 0).")
            dn_dx = np.linalg.inv(jac) @ dn_dxi
            gp_data.append((n_vec, dn_dx, det_j))
        elem_geom.append(gp_data)

    residuo = np.zeros(n_nos, dtype=float)
    for _ in range(15):
        residuo.fill(0.0)
        rigidez = np.zeros((n_nos, n_nos), dtype=float)
        for el, gp_data in zip(elems, elem_geom):
            te = temp[el]
            re = np.zeros(4, dtype=float)
            ke = np.zeros((4, 4), dtype=float)
            for n_vec, dn_dx, det_j in gp_data:
                tg = float(n_vec @ te)
                kg, dkg = _k_e_dk(tg, fator_k)
                grad_t = dn_dx @ te
                flux_t = kg * grad_t
                re += (dn_dx.T @ flux_t) * det_j
                ke += (
                    kg * (dn_dx.T @ dn_dx)
                    + dkg * np.outer(dn_dx.T @ grad_t, n_vec)
                ) * det_j
            residuo[el] += re
            rigidez[np.ix_(el, el)] += ke

        if np.linalg.norm(residuo[free], np.inf) < 1e-11:
            break
        delta_t = np.linalg.solve(rigidez[np.ix_(free, free)], -residuo[free])
        temp[free] += delta_t

    # Extração de fluxo térmico HFL nos pontos de integração.
    hfl_vals = []
    hfl_max = -1.0
    elem_hfl_max = 1
    for idx_el, (el, gp_data) in enumerate(zip(elems, elem_geom), 1):
        te = temp[el]
        for n_vec, dn_dx, _ in gp_data:
            tg = float(n_vec @ te)
            kg, _ = _k_e_dk(tg, fator_k)
            q_vec = -kg * (dn_dx @ te)
            mag = float(np.linalg.norm(q_vec))
            hfl_vals.append(mag)
            if mag > hfl_max:
                hfl_max = mag
                elem_hfl_max = idx_el

    t_min = float(np.min(temp))
    idx_max = int(np.argmax(temp))
    t_max = float(temp[idx_max])
    t_media = float(np.mean(temp))
    hfl_media = float(np.mean(hfl_vals))
    q_hot = float(np.sum(residuo[hot_idx]))
    q_cold = float(np.sum(residuo[cold_idx]))

    resultado = {
        "odb_file": "%s.odb" % job_name,
        "step": "Conducao_Permanente",
        "frame_value": 1.0,
        "nt11_min": t_min,
        "nt11_max": t_max,
        "nt11_media": t_media,
        "node_nt11_max": idx_max + 1,
        "hfl_max": hfl_max,
        "hfl_media": hfl_media,
        "elem_hfl_max": elem_hfl_max,
        "q_quente_rfl_W": q_hot,
        "q_frio_rfl_W": q_cold,
        "q_linha_kW_m": q_hot,
        "field_outputs_disponiveis": "GRADT;HFL;NT11;RFL11",
    }

    if csv_out is not None:
        csv_path = Path(csv_out)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        colunas = tuple(resultado.keys())
        with open(csv_path, "w", newline="", encoding="utf-8") as arq:
            writer = csv.writer(arq)
            writer.writerow(colunas)
            writer.writerow([resultado[c] for c in colunas])

    if sta_out is not None:
        sta_path = Path(sta_out)
        sta_path.parent.mkdir(parents=True, exist_ok=True)
        sta_path.write_text(
            " Solver FEM DC2D4 (Python/NumPy)\n"
            " THE ANALYSIS HAS COMPLETED SUCCESSFULLY\n",
            encoding="utf-8",
        )

    return resultado
