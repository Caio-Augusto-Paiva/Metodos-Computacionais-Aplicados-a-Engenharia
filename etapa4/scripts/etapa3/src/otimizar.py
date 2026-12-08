"""Automação da Etapa 3: estudo paramétrico e otimização no Abaqus.

Integra a parametrização geométrica (D, P), execução automática dos jobs no
Abaqus/Standard, extração de resultados dos arquivos .odb via abaqus python,
estudo paramétrico fatorial 5x5, otimização restrita (Nelder-Mead + COBYLA),
geração de gráficos e exportação para CSV, XLSX, JSON e arquivos .inp.
"""

import argparse
from datetime import datetime
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from uuid import uuid4

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from parametrizar import gerar_inp


ROOT_DIR = Path(__file__).resolve().parent.parent
EXTRATOR = Path(__file__).resolve().parent / "extrair_odb.py"

CAMINHOS_ABAQUS_PADRAO = (
    r"C:\Program Files\SIMULIA\Commands\abaqus.bat",
    r"C:\SIMULIA\Commands\abaqus.bat",
)

# Limites das variáveis de projeto (mm) e modelo inicial (Etapa 1 / Sun et al., 2025)
D_MIN, D_MAX = 0.60, 1.40
P_MIN, P_MAX = 1.80, 2.20
X0_INICIAL = (1.00, 2.00)

# Restrições de projeto
T_PAREDE_MIN = 0.80      # mm: espessura mínima de parede entre furos vizinhos
HFL_MAX_ADM = 16.00      # W/mm^2: pico admissível de fluxo de calor
Q_LINHA_MIN = 60.00      # kW/m: taxa mínima de transferência de calor por célula

# Pesos da penalidade exterior quadrática
W_PAREDE = 50000.0
W_HFL = 10000.0
W_QMIN = 1000.0
W_CAIXA = 100000.0

# Parâmetros de referência do núcleo de Sun et al. (2025) e custo de Haynes 282
PRECO_HAYNES_USD_KG = 85.0       # USD/kg (faixa central da Etapa 1)
N_CELULAS_NUCLEO = 100
COMPRIMENTO_NUCLEO_M = 0.150

GRADE_D = (0.60, 0.80, 1.00, 1.20, 1.40)
GRADE_P = (1.80, 1.90, 2.00, 2.10, 2.20)


def argumentos(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--abaqus",
        default=None,
        help="Caminho do executável abaqus.bat (opcional; detectado automaticamente).",
    )
    parser.add_argument("--t-cold", type=float, default=573.0)
    parser.add_argument("--t-hot", type=float, default=1073.0)
    parser.add_argument("--fator-k", type=float, default=1.0)
    parser.add_argument(
        "--sim-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mac034_etapa3_simulacoes",
    )
    parser.add_argument(
        "--resultados-dir",
        type=Path,
        default=ROOT_DIR / "resultados",
    )
    parser.add_argument(
        "--modelos-dir",
        type=Path,
        default=ROOT_DIR / "modelos",
    )
    return parser.parse_args(argv)


def localizar_abaqus(override):
    comando = override or shutil.which("abaqus") or shutil.which("abaqus.bat")
    if not comando:
        for candidato in CAMINHOS_ABAQUS_PADRAO:
            if Path(candidato).exists():
                comando = candidato
                break
    if not comando:
        raise EnvironmentError(
            "Abaqus não encontrado. Informe o caminho com --abaqus CAMINHO."
        )
    return str(comando)


def _rodar_comando(comando, diretorio, log_nome):
    processo = subprocess.run(
        comando, cwd=diretorio, capture_output=True, text=True
    )
    (diretorio / (log_nome + "_stdout.txt")).write_text(
        processo.stdout, encoding="utf-8"
    )
    (diretorio / (log_nome + "_stderr.txt")).write_text(
        processo.stderr, encoding="utf-8"
    )
    if processo.returncode != 0:
        raise RuntimeError(
            "Comando %s falhou (código %d) em %s.\n%s"
            % (log_nome, processo.returncode, diretorio, processo.stderr[-1500:])
        )


def calcular_metricas_e_restricoes(diametro, passo, raw, t_cold, t_hot, fator_k):
    """Calcula métricas físicas, restrições g_j(D, P) e função objetivo."""
    lado = 2.0 * passo
    parede = passo - diametro
    area_solida = lado * lado - math.pi * (diametro ** 2)
    massa_g_m = area_solida * 8.2
    q_linha = float(raw["q_linha_kW_m"])
    q_especifico = q_linha / (massa_g_m / 1000.0)
    q_densidade = q_linha / (lado * lado)
    potencia_nucleo = q_linha * N_CELULAS_NUCLEO * COMPRIMENTO_NUCLEO_M
    custo_usd_m = (massa_g_m / 1000.0) * PRECO_HAYNES_USD_KG
    custo_usd_kW_m = custo_usd_m / q_linha

    balanco_pct = (
        abs(float(raw["q_quente_rfl_W"]) + float(raw["q_frio_rfl_W"]))
        / abs(float(raw["q_quente_rfl_W"]))
        * 100.0
    )
    hfl_max = float(raw["hfl_max"])

    g1 = T_PAREDE_MIN - parede
    g2 = hfl_max - HFL_MAX_ADM
    g3 = Q_LINHA_MIN - q_linha

    tol = 1e-4
    viavel = (
        (D_MIN - tol <= diametro <= D_MAX + tol)
        and (P_MIN - tol <= passo <= P_MAX + tol)
        and (g1 <= tol)
        and (g2 <= tol)
        and (g3 <= tol)
    )

    pen_caixa = (
        max(0.0, D_MIN - diametro) ** 2
        + max(0.0, diametro - D_MAX) ** 2
        + max(0.0, P_MIN - passo) ** 2
        + max(0.0, passo - P_MAX) ** 2
    )
    phi = (
        -q_especifico
        + W_PAREDE * max(0.0, g1) ** 2
        + W_HFL * max(0.0, g2) ** 2
        + W_QMIN * max(0.0, g3) ** 2
        + W_CAIXA * pen_caixa
    )

    return {
        "D": round(diametro, 6),
        "P": round(passo, 6),
        "L_celula_mm": round(lado, 6),
        "parede_mm": round(parede, 6),
        "T_cold": t_cold,
        "T_hot": t_hot,
        "fator_k": fator_k,
        "area_solida_mm2": area_solida,
        "massa_g_m": massa_g_m,
        "q_linha_kW_m": q_linha,
        "q_especifico_kW_kg": q_especifico,
        "q_densidade_kW_m_mm2": q_densidade,
        "potencia_nucleo_45x45x150_kW": potencia_nucleo,
        "custo_usd_por_kW_m": custo_usd_kW_m,
        "nt11_min": float(raw["nt11_min"]),
        "nt11_max": float(raw["nt11_max"]),
        "nt11_media": float(raw["nt11_media"]),
        "hfl_max": hfl_max,
        "hfl_media": float(raw["hfl_media"]),
        "q_quente_rfl_W": float(raw["q_quente_rfl_W"]),
        "q_frio_rfl_W": float(raw["q_frio_rfl_W"]),
        "balanco_energetico_pct": balanco_pct,
        "g1_parede_mm": g1,
        "g2_hfl_W_mm2": g2,
        "g3_q_min_kW_m": g3,
        "viavel": bool(viavel),
        "funcao_objetivo_J_kW_kg": q_especifico,
        "funcao_penalizada_Phi": phi,
    }


class AvaliadorAbaqus:
    """Executa simulações parametrizadas no Abaqus com cache em memória."""

    def __init__(self, abaqus_cmd, run_dir, t_cold, t_hot, fator_k):
        self.abaqus_cmd = abaqus_cmd
        self.run_dir = run_dir
        self.t_cold = t_cold
        self.t_hot = t_hot
        self.fator_k = fator_k
        self.cache = {}
        self.contador = 0

    def avaliar(self, diametro, passo, tag="eval"):
        d_lim = float(np.clip(diametro, D_MIN, D_MAX))
        p_lim = float(np.clip(passo, P_MIN, P_MAX))
        if p_lim - d_lim < 0.35:
            d_lim = p_lim - 0.35

        chave = (round(d_lim, 4), round(p_lim, 4))
        if chave in self.cache:
            return dict(self.cache[chave])

        self.contador += 1
        job = "%s_%03d_D%s_P%s" % (
            tag,
            self.contador,
            format(d_lim, ".4f").replace(".", "p"),
            format(p_lim, ".4f").replace(".", "p"),
        )
        caso_dir = self.run_dir / job
        caso_dir.mkdir(parents=True, exist_ok=True)
        inp_file = caso_dir / (job + ".inp")
        odb_file = caso_dir / (job + ".odb")
        sta_file = caso_dir / (job + ".sta")
        csv_file = caso_dir / (job + ".csv")

        params = {
            "D": d_lim,
            "P": p_lim,
            "T_cold": self.t_cold,
            "T_hot": self.t_hot,
            "fator_k": self.fator_k,
        }
        malha = gerar_inp(inp_file, params)

        _rodar_comando(
            [self.abaqus_cmd, "job=" + job, "input=" + inp_file.name,
             "interactive", "ask_delete=OFF"],
            caso_dir,
            "solver",
        )
        if not sta_file.exists() or not odb_file.exists():
            raise RuntimeError("Job %s não gerou .sta e .odb." % job)
        sta = sta_file.read_text(encoding="utf-8", errors="replace").upper()
        if "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" not in sta:
            raise RuntimeError("Abaqus não concluiu %s. Veja %s" % (job, sta_file))

        _rodar_comando(
            [self.abaqus_cmd, "python", str(EXTRATOR), odb_file.name,
             csv_file.name, "Conducao_Permanente"],
            caso_dir,
            "extrator",
        )
        if not csv_file.exists():
            raise RuntimeError("Extrator não gerou %s." % csv_file)
        raw = pd.read_csv(csv_file).iloc[0].to_dict()

        reg = calcular_metricas_e_restricoes(
            d_lim, p_lim, raw, self.t_cold, self.t_hot, self.fator_k
        )
        reg["id"] = job
        reg["nos"] = malha["nos"]
        reg["elementos"] = malha["elementos"]
        reg["status_sta"] = "OK"
        reg["penalizacao_caixa"] = (
            abs(diametro - d_lim) > 1e-7 or abs(passo - p_lim) > 1e-7
        )
        self.cache[chave] = dict(reg)
        print(
            "[%03d] D=%.4f P=%.4f t=%.4f | q'=%.2f kW/m | HFL=%.2f | J=%.2f kW/kg | viável=%s"
            % (
                self.contador, reg["D"], reg["P"], reg["parede_mm"],
                reg["q_linha_kW_m"], reg["hfl_max"],
                reg["funcao_objetivo_J_kW_kg"], reg["viavel"],
            ),
            flush=True,
        )
        return reg


def executar_estudo_parametrico(avaliador):
    """Executa estudo fatorial completo 5 x 5 em (D, P) no Abaqus."""
    registros = []
    for d in GRADE_D:
        for p in GRADE_P:
            if p - d < 0.35:
                continue
            reg = avaliador.avaliar(d, p, tag="param")
            registros.append(reg)
    df = pd.DataFrame(registros)
    return df.sort_values(["D", "P"]).reset_index(drop=True)


def executar_otimizacao(avaliador):
    """Executa otimização iterativa no Abaqus (Nelder-Mead + refinamento COBYLA)."""
    historico = []
    melhor_viavel = {"J": -1.0, "reg": None}

    def avaliar_com_log(x, fase):
        d_raw, p_raw = float(x[0]), float(x[1])
        reg = avaliador.avaliar(d_raw, p_raw, tag="opt")

        pen_fora = (
            max(0.0, D_MIN - d_raw) ** 2
            + max(0.0, d_raw - D_MAX) ** 2
            + max(0.0, P_MIN - p_raw) ** 2
            + max(0.0, p_raw - P_MAX) ** 2
        )
        phi_total = reg["funcao_penalizada_Phi"] + W_CAIXA * pen_fora

        if reg["viavel"] and reg["funcao_objetivo_J_kW_kg"] > melhor_viavel["J"]:
            melhor_viavel["J"] = reg["funcao_objetivo_J_kW_kg"]
            melhor_viavel["reg"] = dict(reg)

        item = dict(reg)
        item["avaliacao"] = len(historico) + 1
        item["fase"] = fase
        item["D_solicitado"] = d_raw
        item["P_solicitado"] = p_raw
        item["Phi_avaliacao"] = phi_total
        item["melhor_J_viavel_acumulado"] = (
            melhor_viavel["J"] if melhor_viavel["J"] > 0 else float("nan")
        )
        historico.append(item)
        return item

    # 1. Busca direta Nelder-Mead com penalidade exterior a partir do modelo inicial.
    res_nm = minimize(
        lambda x: avaliar_com_log(x, "Nelder-Mead")["Phi_avaliacao"],
        x0=np.array(X0_INICIAL, dtype=float),
        method="Nelder-Mead",
        options={"xatol": 2e-3, "fatol": 1e-1, "maxiter": 35},
    )

    ponto_partida_refino = np.array(
        [
            melhor_viavel["reg"]["D"] if melhor_viavel["reg"] else res_nm.x[0],
            melhor_viavel["reg"]["P"] if melhor_viavel["reg"] else res_nm.x[1],
        ],
        dtype=float,
    )

    # 2. Refinamento restrito COBYLA para cravar a fronteira ativa das restrições.
    restricoes = (
        {"type": "ineq", "fun": lambda x: float(x[0]) - D_MIN},
        {"type": "ineq", "fun": lambda x: D_MAX - float(x[0])},
        {"type": "ineq", "fun": lambda x: float(x[1]) - P_MIN},
        {"type": "ineq", "fun": lambda x: P_MAX - float(x[1])},
        {"type": "ineq", "fun": lambda x: -avaliar_com_log(x, "COBYLA")["g1_parede_mm"]},
        {"type": "ineq", "fun": lambda x: -avaliar_com_log(x, "COBYLA")["g2_hfl_W_mm2"]},
        {"type": "ineq", "fun": lambda x: -avaliar_com_log(x, "COBYLA")["g3_q_min_kW_m"]},
    )
    minimize(
        lambda x: -avaliar_com_log(x, "COBYLA")["funcao_objetivo_J_kW_kg"],
        x0=ponto_partida_refino,
        method="COBYLA",
        constraints=restricoes,
        options={"rhobeg": 0.05, "tol": 5e-4, "maxiter": 35},
    )

    # 3. Referências: modelo inicial (1.00, 2.00) e melhor 1D com passo fixo (1.20, 2.00).
    reg_inicial = avaliador.avaliar(X0_INICIAL[0], X0_INICIAL[1], tag="ref")
    reg_1d_fixo = avaliador.avaliar(1.20, 2.00, tag="ref")

    df_hist = pd.DataFrame(historico)
    otimo = melhor_viavel["reg"]
    if otimo is None:
        raise RuntimeError("Nenhuma solução viável encontrada na otimização.")

    return df_hist, reg_inicial, reg_1d_fixo, otimo


def montar_tabela_comparacao(reg_inicial, reg_1d, reg_otimo):
    """Monta tabela comparativa quantitativa entre modelo inicial e otimizado."""
    casos = [
        ("Modelo Inicial (Sun et al., 2025 / Etapa 1)", reg_inicial),
        ("Otimizado 1D (Passo fixo P = 2,00 mm)", reg_1d),
        ("Otimizado 2D (D e P livres)", reg_otimo),
    ]
    linhas = []
    j_ini = reg_inicial["funcao_objetivo_J_kW_kg"]
    q_ini = reg_inicial["q_linha_kW_m"]
    m_ini = reg_inicial["massa_g_m"]
    c_ini = reg_inicial["custo_usd_por_kW_m"]

    for rotulo, r in casos:
        linhas.append({
            "cenario": rotulo,
            "D_mm": r["D"],
            "P_mm": r["P"],
            "parede_t_mm": r["parede_mm"],
            "massa_g_m": r["massa_g_m"],
            "q_linha_kW_m": r["q_linha_kW_m"],
            "hfl_max_W_mm2": r["hfl_max"],
            "J_calor_especifico_kW_kg": r["funcao_objetivo_J_kW_kg"],
            "custo_usd_por_kW_m": r["custo_usd_por_kW_m"],
            "potencia_nucleo_kW": r["potencia_nucleo_45x45x150_kW"],
            "viavel": r["viavel"],
            "ganho_J_vs_inicial_pct": (r["funcao_objetivo_J_kW_kg"] - j_ini) / j_ini * 100.0,
            "variacao_q_vs_inicial_pct": (r["q_linha_kW_m"] - q_ini) / q_ini * 100.0,
            "variacao_massa_vs_inicial_pct": (r["massa_g_m"] - m_ini) / m_ini * 100.0,
            "reducao_custo_vs_inicial_pct": (c_ini - r["custo_usd_por_kW_m"]) / c_ini * 100.0,
        })
    return pd.DataFrame(linhas)


def gerar_graficos(df_param, df_hist, df_comp, reg_inicial, reg_otimo, destino):
    """Gera os três painéis gráficos da Etapa 3."""
    # 1. Painel do Estudo Paramétrico
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))

    for p_val, grp in df_param.groupby("P"):
        grp = grp.sort_values("D")
        axes[0, 0].plot(grp["D"], grp["q_linha_kW_m"], "o-", label="P = %.2f mm" % p_val)
        axes[0, 1].plot(grp["D"], grp["hfl_max"], "o-", label="P = %.2f mm" % p_val)
        axes[1, 0].plot(grp["D"], grp["funcao_objetivo_J_kW_kg"], "o-", label="P = %.2f mm" % p_val)

    axes[0, 0].axhline(Q_LINHA_MIN, color="k", linestyle="--", linewidth=1.1, label="Mín. q' = %.0f kW/m" % Q_LINHA_MIN)
    axes[0, 0].set(xlabel="Diâmetro D (mm)", ylabel="q' (kW/m)", title="(a) Calor por unidade de profundidade")
    axes[0, 0].legend(fontsize=8)
    axes[0, 0].grid(True, alpha=0.3)

    axes[0, 1].axhline(HFL_MAX_ADM, color="tab:red", linestyle="--", linewidth=1.2, label="Limite HFL = %.1f W/mm²" % HFL_MAX_ADM)
    axes[0, 1].set(xlabel="Diâmetro D (mm)", ylabel="HFL máximo (W/mm²)", title="(b) Concentração do fluxo térmico")
    axes[0, 1].legend(fontsize=8)
    axes[0, 1].grid(True, alpha=0.3)

    inviaveis = df_param[~df_param["viavel"]]
    axes[1, 0].scatter(inviaveis["D"], inviaveis["funcao_objetivo_J_kW_kg"], facecolors="none", edgecolors="tab:red", s=90, linewidths=1.4, zorder=5, label="Inviável")
    axes[1, 0].set(xlabel="Diâmetro D (mm)", ylabel="J = q'/m' (kW/kg)", title="(c) Calor específico (função objetivo)")
    axes[1, 0].legend(fontsize=8)
    axes[1, 0].grid(True, alpha=0.3)

    piv_j = df_param.pivot(index="P", columns="D", values="funcao_objetivo_J_kW_kg")
    piv_hfl = df_param.pivot(index="P", columns="D", values="hfl_max")
    d_grid, p_grid = np.meshgrid(piv_j.columns.values, piv_j.index.values)
    cf = axes[1, 1].contourf(d_grid, p_grid, piv_j.values, levels=14, cmap="viridis", alpha=0.88)
    fig.colorbar(cf, ax=axes[1, 1], label="J = q'/m' (kW/kg)")
    d_line = np.linspace(D_MIN, D_MAX, 100)
    axes[1, 1].plot(d_line, d_line + T_PAREDE_MIN, "w--", linewidth=1.6, label="t = P - D = 0,80 mm")
    cs_hfl = axes[1, 1].contour(d_grid, p_grid, piv_hfl.values, levels=[HFL_MAX_ADM], colors=["red"], linestyles=["-"], linewidths=1.6)
    axes[1, 1].clabel(cs_hfl, fmt={HFL_MAX_ADM: "HFL=16"}, fontsize=8)
    axes[1, 1].scatter([reg_inicial["D"]], [reg_inicial["P"]], color="white", edgecolor="black", s=90, marker="s", zorder=6, label="Inicial (1,00; 2,00)")
    axes[1, 1].scatter([reg_otimo["D"]], [reg_otimo["P"]], color="gold", edgecolor="black", s=130, marker="*", zorder=7, label="Ótimo (%.3f; %.3f)" % (reg_otimo["D"], reg_otimo["P"]))
    axes[1, 1].set(xlim=(D_MIN, D_MAX), ylim=(P_MIN, P_MAX), xlabel="Diâmetro D (mm)", ylabel="Passo P (mm)", title="(d) Espaço de projeto e fronteiras ativas")
    axes[1, 1].legend(loc="lower right", fontsize=8)

    fig.tight_layout()
    fig.savefig(destino / "estudo_parametrico.png", dpi=150)
    plt.close(fig)

    # 2. Painel de Evolução da Otimização
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5))
    av = df_hist["avaliacao"]
    viav = df_hist["viavel"]

    axes[0].plot(av, df_hist["melhor_J_viavel_acumulado"], "-", color="tab:green", linewidth=2.0, label="Melhor J viável")
    axes[0].scatter(av[viav], df_hist.loc[viav, "funcao_objetivo_J_kW_kg"], color="tab:blue", s=24, label="Avaliação viável")
    axes[0].scatter(av[~viav], df_hist.loc[~viav, "funcao_objetivo_J_kW_kg"], color="tab:red", marker="x", s=30, label="Avaliação inviável")
    axes[0].set(xlabel="Avaliação", ylabel="J = q'/m' (kW/kg)", title="(a) Evolução da função objetivo")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(av, df_hist["D"], "o-", markersize=3, label="D (mm)")
    axes[1].plot(av, df_hist["P"], "s-", markersize=3, label="P (mm)")
    axes[1].plot(av, df_hist["parede_mm"], "^-", markersize=3, label="t = P - D (mm)")
    axes[1].axhline(T_PAREDE_MIN, color="k", linestyle="--", linewidth=1.0, label="t_min = 0,80 mm")
    axes[1].set(xlabel="Avaliação", ylabel="Dimensão (mm)", title="(b) Convergência das variáveis")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, alpha=0.3)

    axes[2].contourf(d_grid, p_grid, piv_j.values, levels=12, cmap="viridis", alpha=0.45)
    axes[2].plot(d_line, d_line + T_PAREDE_MIN, "k--", linewidth=1.2, label="t = 0,80 mm")
    axes[2].plot(df_hist["D"], df_hist["P"], "-", color="gray", alpha=0.6, linewidth=1.0)
    axes[2].scatter(df_hist.loc[viav, "D"], df_hist.loc[viav, "P"], color="tab:blue", s=22, zorder=4)
    axes[2].scatter(df_hist.loc[~viav, "D"], df_hist.loc[~viav, "P"], color="tab:red", marker="x", s=26, zorder=4)
    axes[2].scatter([reg_inicial["D"]], [reg_inicial["P"]], color="white", edgecolor="black", s=80, marker="s", zorder=6, label="Inicial")
    axes[2].scatter([reg_otimo["D"]], [reg_otimo["P"]], color="gold", edgecolor="black", s=130, marker="*", zorder=7, label="Ótimo")
    axes[2].set(xlim=(D_MIN, D_MAX), ylim=(P_MIN, P_MAX), xlabel="Diâmetro D (mm)", ylabel="Passo P (mm)", title="(c) Trajetória no plano (D, P)")
    axes[2].legend(loc="lower right", fontsize=8)

    fig.tight_layout()
    fig.savefig(destino / "evolucao_otimizacao.png", dpi=150)
    plt.close(fig)

    # 3. Gráfico Comparativo Inicial vs Otimizado 1D vs Otimizado 2D
    fig, axes = plt.subplots(1, 4, figsize=(14.5, 4.2))
    labels = ["Inicial\n(1,00; 2,00)", "Otim. 1D\n(1,20; 2,00)", "Otim. 2D\n(%.2f; %.2f)" % (reg_otimo["D"], reg_otimo["P"])]
    cores = ["#6c757d", "#1f77b4", "#2ca02c"]
    metricas = [
        ("q_linha_kW_m", "Taxa de calor q' (kW/m)", "Taxa de calor q'"),
        ("massa_g_m", "Massa sólida m' (g/m)", "Massa por metro"),
        ("J_calor_especifico_kW_kg", "J = q'/m' (kW/kg)", "Calor específico (Objetivo)"),
        ("custo_usd_por_kW_m", "Custo (USD / (kW/m))", "Custo material por kW/m"),
    ]
    for ax, (col, ylabel, titulo) in zip(axes, metricas):
        vals = df_comp[col].values
        bars = ax.bar(labels, vals, color=cores, width=0.58)
        ax.set(ylabel=ylabel, title=titulo)
        ax.grid(True, axis="y", alpha=0.3)
        for bar, val in zip(bars, vals):
            ax.text(bar.get_x() + bar.get_width() / 2.0, val * 1.015, "%.2f" % val, ha="center", va="bottom", fontsize=8.5)
        ax.set_ylim(0, max(vals) * 1.15)
        ax.tick_params(axis="x", labelsize=8.5)

    fig.tight_layout()
    fig.savefig(destino / "comparacao_inicial_vs_otimizado.png", dpi=150)
    plt.close(fig)


def exportar_resultados(df_param, df_hist, df_comp, reg_inicial, reg_1d, reg_otimo, args, execucao_id, total_jobs):
    destino = args.resultados_dir
    destino.mkdir(parents=True, exist_ok=True)
    args.modelos_dir.mkdir(parents=True, exist_ok=True)

    df_param.to_csv(destino / "estudo_parametrico.csv", index=False)
    df_hist.to_csv(destino / "historico_otimizacao.csv", index=False)
    df_comp.to_csv(destino / "comparacao_solucoes.csv", index=False)

    df_formula = pd.DataFrame([
        {"item": "Variável D (mm)", "valor": "[%.2f, %.2f]" % (D_MIN, D_MAX)},
        {"item": "Variável P (mm)", "valor": "[%.2f, %.2f]" % (P_MIN, P_MAX)},
        {"item": "Modelo inicial (D0, P0)", "valor": "(%.2f, %.2f) mm" % X0_INICIAL},
        {"item": "Função objetivo", "valor": "Maximizar J(D, P) = q'(D, P) / [m'(D, P)/1000] [kW/kg]"},
        {"item": "Restrição g1 (parede)", "valor": "t = P - D >= %.2f mm" % T_PAREDE_MIN},
        {"item": "Restrição g2 (fluxo)", "valor": "HFL_max <= %.2f W/mm^2" % HFL_MAX_ADM},
        {"item": "Restrição g3 (calor)", "valor": "q' >= %.2f kW/m" % Q_LINHA_MIN},
        {"item": "Método de otimização", "valor": "Nelder-Mead (penalidade exterior) + refinamento COBYLA"},
        {"item": "Melhor solução 2D (D*, P*)", "valor": "(%.4f, %.4f) mm" % (reg_otimo["D"], reg_otimo["P"])},
        {"item": "Solver", "valor": "Abaqus/Standard Learning Edition 2026"},
    ])

    with pd.ExcelWriter(destino / "resultados_etapa3.xlsx", engine="openpyxl") as writer:
        df_param.to_excel(writer, sheet_name="Estudo_Parametrico", index=False)
        df_hist.to_excel(writer, sheet_name="Historico_Otimizacao", index=False)
        df_comp.to_excel(writer, sheet_name="Comparacao_Solucoes", index=False)
        df_formula.to_excel(writer, sheet_name="Formulacao_Resumida", index=False)

    gerar_graficos(df_param, df_hist, df_comp, reg_inicial, reg_otimo, destino)

    gerar_inp(
        args.modelos_dir / "modelo_inicial_D1p0_P2p0.inp",
        {"D": reg_inicial["D"], "P": reg_inicial["P"], "T_cold": args.t_cold, "T_hot": args.t_hot, "fator_k": args.fator_k},
    )
    gerar_inp(
        args.modelos_dir / "modelo_otimizado.inp",
        {"D": reg_otimo["D"], "P": reg_otimo["P"], "T_cold": args.t_cold, "T_hot": args.t_hot, "fator_k": args.fator_k},
    )

    resumo = {
        "execucao_id": execucao_id,
        "gerado_em": datetime.now().isoformat(),
        "solver": "Abaqus/Standard Learning Edition 2026",
        "jobs_abaqus_executados": int(total_jobs),
        "simulacoes_parametrico": int(len(df_param)),
        "avaliacoes_otimizacao": int(len(df_hist)),
        "formulacao": {
            "limites_D_mm": [D_MIN, D_MAX],
            "limites_P_mm": [P_MIN, P_MAX],
            "parede_min_mm": T_PAREDE_MIN,
            "hfl_max_adm_W_mm2": HFL_MAX_ADM,
            "q_min_kW_m": Q_LINHA_MIN,
        },
        "modelo_inicial": {
            "D_mm": reg_inicial["D"],
            "P_mm": reg_inicial["P"],
            "parede_mm": reg_inicial["parede_mm"],
            "q_linha_kW_m": reg_inicial["q_linha_kW_m"],
            "massa_g_m": reg_inicial["massa_g_m"],
            "J_kW_kg": reg_inicial["funcao_objetivo_J_kW_kg"],
            "hfl_max_W_mm2": reg_inicial["hfl_max"],
        },
        "melhor_solucao_1d": {
            "D_mm": reg_1d["D"],
            "P_mm": reg_1d["P"],
            "parede_mm": reg_1d["parede_mm"],
            "q_linha_kW_m": reg_1d["q_linha_kW_m"],
            "massa_g_m": reg_1d["massa_g_m"],
            "J_kW_kg": reg_1d["funcao_objetivo_J_kW_kg"],
            "hfl_max_W_mm2": reg_1d["hfl_max"],
        },
        "melhor_solucao_2d": {
            "D_mm": reg_otimo["D"],
            "P_mm": reg_otimo["P"],
            "parede_mm": reg_otimo["parede_mm"],
            "q_linha_kW_m": reg_otimo["q_linha_kW_m"],
            "massa_g_m": reg_otimo["massa_g_m"],
            "J_kW_kg": reg_otimo["funcao_objetivo_J_kW_kg"],
            "hfl_max_W_mm2": reg_otimo["hfl_max"],
            "balanco_energetico_pct": reg_otimo["balanco_energetico_pct"],
            "viavel": reg_otimo["viavel"],
        },
    }
    (destino / "resumo_otimizacao.json").write_text(
        json.dumps(resumo, indent=2, ensure_ascii=False), encoding="utf-8"
    )


def main(argv=None):
    args = argumentos(argv)
    abaqus_cmd = localizar_abaqus(args.abaqus)
    execucao_id = datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid4().hex[:6]
    run_dir = args.sim_dir / execucao_id
    run_dir.mkdir(parents=True, exist_ok=True)

    print("[Etapa 3] Abaqus: %s | Pasta temporária: %s" % (abaqus_cmd, run_dir), flush=True)
    avaliador = AvaliadorAbaqus(
        abaqus_cmd, run_dir, args.t_cold, args.t_hot, args.fator_k
    )

    df_param = executar_estudo_parametrico(avaliador)
    print("[Etapa 3] Estudo paramétrico concluído: %d simulações." % len(df_param), flush=True)

    df_hist, reg_inicial, reg_1d, reg_otimo = executar_otimizacao(avaliador)
    print(
        "[Etapa 3] Otimização concluída: %d avaliações (%d jobs únicos no Abaqus)."
        % (len(df_hist), avaliador.contador),
        flush=True,
    )

    df_comp = montar_tabela_comparacao(reg_inicial, reg_1d, reg_otimo)
    exportar_resultados(
        df_param, df_hist, df_comp, reg_inicial, reg_1d, reg_otimo,
        args, execucao_id, avaliador.contador
    )

    print("\n=== COMPARAÇÃO QUANTITATIVA (INICIAL vs OTIMIZADO) ===")
    print(
        df_comp[[
            "cenario", "D_mm", "P_mm", "parede_t_mm", "massa_g_m",
            "q_linha_kW_m", "hfl_max_W_mm2", "J_calor_especifico_kW_kg",
            "ganho_J_vs_inicial_pct", "reducao_custo_vs_inicial_pct"
        ]].to_string(index=False)
    )
    print("[OK] Resultados da Etapa 3 salvos em %s" % args.resultados_dir)


if __name__ == "__main__":
    try:
        main()
    except Exception as erro:
        print("[ERRO] %s" % erro, file=sys.stderr)
        sys.exit(1)
