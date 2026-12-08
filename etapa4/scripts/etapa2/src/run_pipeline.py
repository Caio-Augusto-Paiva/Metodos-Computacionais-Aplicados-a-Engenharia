"""Automação da Etapa 2: geometria, malha, jobs, ODB e validação."""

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
import pandas as pd

from parametrizar import gerar_inp


ROOT_DIR = Path(__file__).resolve().parent.parent
EXTRATOR = Path(__file__).resolve().parent / "extrair_odb.py"
REFERENCIA_MANUAL = ROOT_DIR / "referencias" / "referencia_manual_D1p2.csv"
REFERENCIA_Q_KW_M = {
    0.6: 35.4678,
    0.8: 43.2254,
    1.0: 53.1159,
    1.2: 66.8409,
    1.4: 87.5081,
}


def argumentos(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--diametros", nargs="+", type=float,
                        default=[0.6, 1.0, 1.2], metavar="D_MM",
                        help="Pelo menos três diâmetros distintos entre 0,6 e 1,4 mm")
    parser.add_argument("--t-cold", type=float, default=573.0)
    parser.add_argument("--t-hot", type=float, default=1073.0)
    parser.add_argument("--fator-k", type=float, default=1.0)
    parser.add_argument("--abaqus", default=None,
                        help="Caminho do executável abaqus.bat (opcional)")
    parser.add_argument("--sim-dir", type=Path,
                        default=Path(tempfile.gettempdir()) /
                        "mac034_simulacoes_abaqus")
    parser.add_argument("--resultados-dir", type=Path,
                        default=ROOT_DIR / "resultados")
    args = parser.parse_args(argv)
    if len(args.diametros) < 3 or len(set(args.diametros)) != len(args.diametros):
        parser.error("Informe pelo menos três diâmetros distintos.")
    if any(not 0.6 <= d <= 1.4 or not math.isfinite(d)
           for d in args.diametros):
        parser.error("Os diâmetros devem estar entre 0,6 e 1,4 mm.")
    return args


def localizar_abaqus(override):
    comando = override or shutil.which("abaqus") or shutil.which("abaqus.bat")
    if not comando:
        raise EnvironmentError("Abaqus não encontrado. Use --abaqus CAMINHO.")
    return str(comando)


def rodar(comando, diretorio, log_nome):
    processo = subprocess.run(comando, cwd=diretorio,
                              capture_output=True, text=True)
    (diretorio / (log_nome + "_stdout.txt")).write_text(
        processo.stdout, encoding="utf-8")
    (diretorio / (log_nome + "_stderr.txt")).write_text(
        processo.stderr, encoding="utf-8")
    if processo.returncode != 0:
        raise RuntimeError("Comando %s falhou (código %d). Veja os logs em %s.\n%s" %
                           (log_nome, processo.returncode, diretorio,
                            processo.stderr[-2000:]))


def executar_caso(abaqus_cmd, caso, run_dir, resultados_dir):
    caso_dir = run_dir / caso["id"]
    caso_dir.mkdir(parents=True)
    job = caso["id"]
    inp_file = caso_dir / (job + ".inp")
    odb_file = caso_dir / (job + ".odb")
    sta_file = caso_dir / (job + ".sta")
    csv_file = caso_dir / (job + ".csv")

    malha = gerar_inp(inp_file, caso)
    print("[%s] D=%s mm; %d nós; %d elementos" %
          (job, caso["D"], malha["nos"], malha["elementos"]), flush=True)
    rodar([abaqus_cmd, "job=" + job, "input=" + inp_file.name,
           "interactive", "ask_delete=OFF"], caso_dir, "solver")
    if not sta_file.exists() or not odb_file.exists():
        raise RuntimeError("%s não gerou .sta e .odb" % job)
    sta = sta_file.read_text(encoding="utf-8", errors="replace").upper()
    if "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" not in sta:
        raise RuntimeError("Abaqus não concluiu %s. Veja %s" % (job, sta_file))

    rodar([abaqus_cmd, "python", str(EXTRATOR), odb_file.name,
           csv_file.name, "Conducao_Permanente"], caso_dir, "extrator")
    if not csv_file.exists():
        raise RuntimeError("Extrator não criou %s" % csv_file)
    df = pd.read_csv(csv_file)
    if len(df) != 1:
        raise ValueError("Extrator deveria gerar uma linha por ODB: %s" % csv_file)
    for chave, valor in caso.items():
        df[chave] = valor
    df["parede_mm"] = 2.0 - caso["D"]
    df["area_solida_mm2"] = 16.0 - math.pi * caso["D"] ** 2
    df["massa_g_m"] = df["area_solida_mm2"] * 8.2
    df["nos"] = malha["nos"]
    df["elementos"] = malha["elementos"]
    df["status_sta"] = "OK"
    df["balanco_energetico_pct"] = (
        abs(df["q_quente_rfl_W"] + df["q_frio_rfl_W"])
        / abs(df["q_quente_rfl_W"]) * 100.0
    )
    # Preserva a evidência individual junto aos resultados de entrega.
    pasta_casos = resultados_dir / "casos" / run_dir.name
    pasta_casos.mkdir(parents=True, exist_ok=True)
    csv_entrega = pasta_casos / csv_file.name
    shutil.copy2(csv_file, csv_entrega)
    return df, {"id": job, "D_mm": caso["D"], "inp": str(inp_file),
                "odb": str(odb_file), "sta": str(sta_file),
                "csv": str(csv_file), "csv_entrega": str(csv_entrega)}


def validar(df, args):
    if len(df) < 3 or df["D"].nunique() < 3:
        raise ValueError("A validação requer pelo menos três geometrias distintas.")
    numericas = ["nt11_min", "nt11_max", "hfl_max", "q_quente_rfl_W",
                "q_frio_rfl_W", "balanco_energetico_pct"]
    if df[numericas].isna().any().any():
        raise ValueError("Há grandezas ausentes nos ODBs.")
    if ((df["nt11_min"] - args.t_cold).abs() > 0.1).any() or \
       ((df["nt11_max"] - args.t_hot).abs() > 0.1).any():
        raise ValueError("Temperaturas não satisfazem as condições de contorno.")
    if (df["q_quente_rfl_W"] <= 0).any() or \
       (df["q_frio_rfl_W"] >= 0).any():
        raise ValueError("Sinais de RFL11 incompatíveis com entrada/saída de calor.")
    if (df["balanco_energetico_pct"] > 0.01).any():
        raise ValueError("Desbalanço energético acima de 0,01%.")
    ordenado = df.sort_values("D")
    if not ordenado["q_linha_kW_m"].is_monotonic_increasing:
        raise ValueError("q' não aumentou com D, contrariando a Etapa 1.")

    # A referência da Etapa 1 vale para as temperaturas originais.
    df["q_ref_etapa1_kW_m"] = float("nan")
    df["erro_ref_pct"] = float("nan")
    df["q_ref_manual_kW_m"] = float("nan")
    df["erro_manual_pct"] = float("nan")
    if (args.t_cold, args.t_hot, args.fator_k) == (573.0, 1073.0, 1.0):
        for i, row in df.iterrows():
            referencia = next((q for d, q in REFERENCIA_Q_KW_M.items()
                               if abs(row["D"] - d) < 1e-9), None)
            if referencia is not None:
                df.at[i, "q_ref_etapa1_kW_m"] = referencia
                df.at[i, "erro_ref_pct"] = abs(
                    row["q_linha_kW_m"] - referencia) / referencia * 100.0
        if (df["erro_ref_pct"].dropna() > 1.0).any():
            raise ValueError("Diferença da Etapa 1 superior a 1%.")
        tem_d_manual = any(abs(d - 1.2) < 1e-9 for d in df["D"])
        if tem_d_manual and not REFERENCIA_MANUAL.exists():
            raise FileNotFoundError("Referência independente ausente: %s" %
                                    REFERENCIA_MANUAL)
        if tem_d_manual:
            ref = pd.read_csv(REFERENCIA_MANUAL)
            if len(ref) != 1 or \
               ref.loc[0, "step"] != "Conducao_Permanente" or \
               abs(float(ref.loc[0, "nt11_min"]) - 573.0) > 0.1 or \
               abs(float(ref.loc[0, "nt11_max"]) - 1073.0) > 0.1:
                raise ValueError("Arquivo da referência independente inválido.")
            q_ref = float(ref.loc[0, "q_linha_kW_m"])
            for i, row in df.iterrows():
                if abs(row["D"] - 1.2) < 1e-9:
                    df.at[i, "q_ref_manual_kW_m"] = q_ref
                    df.at[i, "erro_manual_pct"] = abs(
                        row["q_linha_kW_m"] - q_ref) / q_ref * 100.0
            if (df["erro_manual_pct"].dropna() > 1.0).any():
                raise ValueError("Diferença da execução independente acima de 1%.")


def exportar(df, args, manifesto):
    destino = args.resultados_dir
    destino.mkdir(parents=True, exist_ok=True)
    df = df.sort_values("D").reset_index(drop=True)
    df.to_csv(destino / "resultados_consolidados.csv", index=False)
    with pd.ExcelWriter(destino / "resultados_consolidados.xlsx",
                        engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="Resumo_Consolidado", index=False)
        for _, row in df.iterrows():
            df.loc[df["id"] == row["id"]].to_excel(
                writer, sheet_name=row["id"][:31], index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4))
    axes[0].plot(df["D"], df["q_linha_kW_m"], "o-", label="Automação")
    if df["q_ref_etapa1_kW_m"].notna().any():
        ref = df.dropna(subset=["q_ref_etapa1_kW_m"])
        axes[0].scatter(ref["D"], ref["q_ref_etapa1_kW_m"],
                        marker="x", s=70, label="Etapa 1")
    axes[0].set(xlabel="Diâmetro D (mm)", ylabel="q' (kW/m)",
                title="Calor por unidade de profundidade")
    axes[0].legend()
    axes[1].plot(df["D"], df["hfl_max"], "o-", color="tab:red")
    axes[1].set(xlabel="Diâmetro D (mm)", ylabel="HFL máximo (W/mm²)",
                title="Pico de fluxo de calor")
    for eixo in axes:
        eixo.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(destino / "validacao_termica.png", dpi=150)
    plt.close(fig)

    manifesto["resumo"] = {
        "simulacoes": len(df),
        "referencia_independente": str(REFERENCIA_MANUAL)
        if REFERENCIA_MANUAL.exists() else None,
        "erro_ref_max_pct": float(df["erro_ref_pct"].max())
        if df["erro_ref_pct"].notna().any() else None,
        "erro_manual_max_pct": float(df["erro_manual_pct"].max())
        if df["erro_manual_pct"].notna().any() else None,
        "balanco_max_pct": float(df["balanco_energetico_pct"].max()),
    }
    (destino / "manifesto_execucao.json").write_text(
        json.dumps(manifesto, indent=2, ensure_ascii=False), encoding="utf-8")
    print(df[["D", "nos", "q_linha_kW_m", "q_ref_etapa1_kW_m",
              "erro_ref_pct", "q_ref_manual_kW_m", "erro_manual_pct",
              "balanco_energetico_pct"]].to_string(index=False))
    print("[OK] Resultados em %s" % destino)


def main(argv=None):
    args = argumentos(argv)
    abaqus_cmd = localizar_abaqus(args.abaqus)
    execucao_id = datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + \
        uuid4().hex[:6]
    run_dir = args.sim_dir / execucao_id
    run_dir.mkdir(parents=True)
    args.resultados_dir.mkdir(parents=True, exist_ok=True)
    print("Execução: %s" % run_dir, flush=True)
    dfs = []
    manifesto = {"execucao_id": execucao_id,
                 "gerado_em": datetime.now().isoformat(),
                 "abaqus": abaqus_cmd, "casos": []}
    for diametro in args.diametros:
        id_caso = "D_" + format(diametro, ".8g").replace(".", "p")
        caso = {"id": id_caso, "D": diametro, "T_cold": args.t_cold,
                "T_hot": args.t_hot, "fator_k": args.fator_k}
        df, arquivos = executar_caso(abaqus_cmd, caso, run_dir,
                                     args.resultados_dir)
        dfs.append(df)
        manifesto["casos"].append(arquivos)
    consolidado = pd.concat(dfs, ignore_index=True)
    validar(consolidado, args)
    exportar(consolidado, args, manifesto)


if __name__ == "__main__":
    try:
        main()
    except Exception as erro:
        print("[ERRO] %s" % erro, file=sys.stderr)
        sys.exit(1)
