# -*- coding: utf-8 -*-
"""Lê o ODB no Python do Abaqus e exporta as grandezas da célula térmica."""

from __future__ import print_function

import csv
import os
import sys

from odbAccess import openOdb


def _set_nodal(odb, nome):
    for chave in odb.rootAssembly.nodeSets.keys():
        if chave.upper() == nome.upper():
            return odb.rootAssembly.nodeSets[chave]
    for instancia in odb.rootAssembly.instances.values():
        for chave in instancia.nodeSets.keys():
            if chave.upper() == nome.upper():
                return instancia.nodeSets[chave]
    raise KeyError("Set nodal %s ausente no ODB" % nome)


def _reacoes_campo(campo, regiao):
    valores = campo.getSubset(region=regiao).values
    if not valores:
        raise ValueError("RFL11 vazio na parede %s" % regiao.name)
    return sum(float(v.data) for v in valores)


def extrair_resumo_odb(odb_path, csv_out,
                       step_name="Conducao_Permanente"):
    odb = openOdb(path=odb_path, readOnly=True)
    try:
        if step_name not in odb.steps:
            raise KeyError("Step %s ausente no ODB" % step_name)
        step = odb.steps[step_name]
        if not step.frames:
            raise ValueError("Step %s não possui frames" % step_name)
        frame = step.frames[-1]
        campos = frame.fieldOutputs
        for nome in ("NT11", "HFL", "RFL11"):
            if nome not in campos or not campos[nome].values:
                raise ValueError("Campo %s ausente ou vazio no frame final" % nome)

        temperaturas = campos["NT11"].values
        fluxos = campos["HFL"].values
        t_min = min(float(v.data) for v in temperaturas)
        t_max_valor = max(temperaturas, key=lambda v: float(v.data))
        t_max = float(t_max_valor.data)
        t_media = sum(float(v.data) for v in temperaturas) / len(temperaturas)
        h_max_valor = max(fluxos, key=lambda v: float(v.magnitude))
        h_max = float(h_max_valor.magnitude)
        h_media = sum(float(v.magnitude) for v in fluxos) / len(fluxos)

        q_hot = _reacoes_campo(campos["RFL11"],
                                _set_nodal(odb, "Hot_Walls"))
        q_cold = _reacoes_campo(campos["RFL11"],
                                 _set_nodal(odb, "Cold_Walls"))
        # Seção de 1 mm: q'[W/m] = RFL11[W] * 1000;
        # numericamente q'[kW/m] = RFL11[W].
        colunas = (
            "odb_file", "step", "frame_value", "nt11_min", "nt11_max",
            "nt11_media", "node_nt11_max", "hfl_max", "hfl_media",
            "elem_hfl_max", "q_quente_rfl_W", "q_frio_rfl_W",
            "q_linha_kW_m", "field_outputs_disponiveis",
        )
        valores = (
            os.path.basename(odb_path), step.name, float(frame.frameValue),
            t_min, t_max, t_media, int(t_max_valor.nodeLabel),
            h_max, h_media, int(h_max_valor.elementLabel),
            q_hot, q_cold, q_hot, ";".join(campos.keys()),
        )
        with open(csv_out, "w", newline="") as arquivo:
            writer = csv.writer(arquivo)
            writer.writerow(colunas)
            writer.writerow(valores)
        print("[OK] Extraído:", csv_out)
    finally:
        odb.close()


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        print("Uso: abaqus python extrair_odb.py <arquivo.odb> <saida.csv> [step]")
        sys.exit(2)
    extrair_resumo_odb(sys.argv[1], sys.argv[2],
                       sys.argv[3] if len(sys.argv) == 4 else
                       "Conducao_Permanente")
