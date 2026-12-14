#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
SSR Multigenome In Silico PCR & Size Homoplasy Auditor (OOP, Scalable, RU/EN)
Мультигеномный OOP-аудитор SSR-маркеров и скрытой размерной гомоплазии (RU/EN)
================================================================================

[EN]
A scalable, Object-Oriented Python pipeline for high-throughput in silico PCR,
copy-number / paralog auditing, population informativeness metrics (Call Rate,
Na, He, PIC, PI_hom, PI_HW), multiple sequence alignment (MAFFT or built-in
affine Needleman-Wunsch), mechanistic classification of size homoplasy
(Type 1, Type 2, Type 3), and publication-grade vector figure generation.

Supports feeding ANY number of:
  1. Primer pairs / markers (TSV, CSV, or Excel table);
  2. Whole-genome assemblies (directory of .fna/.fa/.fasta[.gz], explicit list
     of files, or a manifest table);
  3. Reference / clone / EST sequences in FASTA format (e.g. GenBank records)
     to be aligned alongside genome-extracted amplicons, or direct FASTA mode.

[RU]
Масштабируемый объектно-ориентированный (ООП) Python-пайплайн для массового
in silico ПЦР, аудита копийности и паралогов, расчёта популяционных метрик
(Call Rate, Na, He, PIC, PI_hom, PI_HW), множественного выравнивания (MAFFT
или встроенный аффинный Needleman-Wunsch), механистической классификации
скрытой размерной гомоплазии (Type 1, Type 2, Type 3) и построения
публикационных векторных рисунков.

Позволяет подавать на вход ЛЮБОЕ количество:
  1. Маркеров / пар праймеров (таблица TSV, CSV или Excel);
  2. Полногеномных сборок (папка с .fna/.fa/.fasta[.gz], явный список файлов
     или таблица-манифест);
  3. Референсных / клоновых / EST-последовательностей в формате FASTA (например,
     записи GenBank) для совместного выравнивания с ампликонами сборок, а также
     прямой анализ готовых FASTA-выборок.
================================================================================
"""

import os
import re
import gzip
import json
import math
import shutil
import argparse
import tempfile
import subprocess
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple, Any
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec


# ==============================================================================
# 1. CONFIGURATION & DATA MODELS / КОНФИГУРАЦИЯ И МОДЕЛИ ДАННЫХ
# ==============================================================================
@dataclass
class AuditConfig:
    """
    [EN] Central configuration for the multigenome SSR & homoplasy audit pipeline.
    [RU] Центральная конфигурация пайплайна мультигеномного аудита SSR и гомоплазии.
    """
    # [EN] Primer matching parameters | [RU] Параметры посадки праймеров
    seed_len: int = 10               # Exact 3'-seed match length (bp) / Точный 3'-сид (п.н.)
    max_mm_5prime: int = 1           # Max mismatches in 5'-region / Макс. несовпадений в 5'-области
    relaxed_mm_check: int = 2        # Off-target paralog check threshold / Порог проверки слабых паралогов
    min_amplicon_bp: int = 60        # Min PCR product length (bp) / Мин. длина ампликона (п.н.)
    max_amplicon_bp: int = 1500      # Max PCR product length (bp) / Макс. длина ампликона (п.н.)

    # [EN] Homoplasy & alignment parameters | [RU] Параметры анализа гомоплазии и выравнивания
    min_indel_bp: int = 2            # Min compensating indel size (bp) / Мин. размер компенсирующего индела (п.н.)
    use_mafft: bool = True           # Prefer external MAFFT if installed / Использовать MAFFT при наличии
    mafft_bin: Optional[str] = None  # Explicit path to mafft binary / Явный путь к бинарнику mafft

    # [EN] Execution & caching | [RU] Производительность и кеширование
    max_workers: Optional[int] = None      # Parallel worker processes / Число параллельных процессов
    chunk_size_bp: int = 8_000_000         # Chromosome streaming chunk / Размер чанка хромосомы (п.н.)
    use_cache: bool = True                 # Cache extracted amplicons / Кешировать ампликоны (JSON.gz)
    min_genome_file_bytes: int = 1_000_000 # Min file size when auto-scanning dir / Мин. размер файла сборки

    # [EN] Output & visualization | [RU] Экспорт и визуализация
    lang: str = "bilingual"          # "en", "ru", or "bilingual" / Язык сообщений и подписей
    render_figures: bool = True      # Render v4style PNG + PDF cards / Строить рисунки v4style
    top_n_figures_per_type: int = 5  # Max figures per homoplasy type / Макс. рисунков на каждый тип
    show_figure_title: bool = False  # False = MDPI standard (no top title) / Без верхнего заголовка (MDPI)
    figure_dpi: int = 300            # Print-ready resolution / Разрешение для печати (DPI)


@dataclass
class MarkerSpec:
    """
    [EN] Represents a single SSR marker (primer pair + optional metadata).
    [RU] Описание одного SSR-маркера (пара праймеров + метаданные).
    """
    marker_id: str
    f_primer: str
    r_primer: str
    motif: str = "-"
    reference: str = "-"
    extra: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ReferenceSequence:
    """
    [EN] Optional external reference sequence (e.g., GenBank clone, EST, BAC)
         to be aligned alongside genome-derived amplicons.
    [RU] Опциональная внешняя референсная последовательность (клон GenBank, EST, BAC)
         для совместного выравнивания с ампликонами из геномных сборок.
    """
    seq_id: str
    sequence: str
    marker_id: Optional[str] = None
    description: str = ""


@dataclass
class GenomeAssembly:
    """
    [EN] Represents a whole-genome assembly FASTA file.
    [RU] Описание полногеномной сборки (FASTA-файл).
    """
    name: str
    fasta_path: str
    metadata: Dict[str, Any] = field(default_factory=dict)


@dataclass
class AmpliconHit:
    """
    [EN] Single in silico PCR hit on a specific chromosome/contig.
    [RU] Единичная посадка праймеров на конкретной хромосоме или контиге.
    """
    genome_name: str
    marker_id: str
    chr_id: str
    start_1based: int
    end_1based: int
    strand: str
    amplicon_bp: int
    mm_f: int
    mm_r: int
    tier: str       # "Strict" or "Relaxed"
    sequence: str   # 5'->3' amplicon sequence (F_primer ... revcomp(R_primer))


@dataclass
class HomoplasyEvent:
    """
    [EN] Mechanistic classification result for an equal-length allele group.
    [RU] Результат механистической классификации группы равновеликих аллелей.
    """
    marker_id: str
    reference: str
    single_locus: bool
    max_copies_strict: int
    amplified_genomes: int
    peak_bp: int
    equal_len_samples: int
    category: str
    delta_bp: int
    ssr_motif: str
    h1_reps: int
    h2_reps: int
    ssr_gap_block: str
    flank_gap_block: str
    dist_between_bp: int
    n_snps: int
    h1_n: int
    h2_n: int
    h1_samples: str
    h2_samples: str
    aligned_records: List[Tuple[str, str]] = field(default_factory=list)
    ssr_gap_span: Optional[Tuple[int, int]] = None
    flank_gap_span: Optional[Tuple[int, int]] = None


# ==============================================================================
# 2. SEQUENCE UTILITIES & ALIGNMENT ENGINE / УТИЛИТЫ ДНК И ВЫРАВНИВАНИЕ
# ==============================================================================
class SequenceUtils:
    """
    [EN] Static bioinformatics utilities: IUPAC matching, 2-bit k-mer encoding,
         tandem repeat detection, MAFFT wrapper, and affine Needleman-Wunsch.
    [RU] Статические биоинформатические утилиты: коды IUPAC, 2-битное кодирование
         сидов, поиск тандемных повторов, обёртка MAFFT и аффинный Needleman-Wunsch.
    """
    IUPAC_MAP: Dict[str, set] = {
        "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"},
        "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
        "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"}, "D": {"A", "G", "T"},
        "H": {"A", "C", "T"}, "V": {"A", "C", "G"}, "N": {"A", "C", "G", "T"},
    }
    COMP_TABLE = str.maketrans(
        "ACGTRYKMSWBDHVNacgtrykmswbdhvn",
        "TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
    )
    BASE_LUT = np.full(256, 255, dtype=np.uint8)
    BASE_LUT[ord("A")] = 0
    BASE_LUT[ord("C")] = 1
    BASE_LUT[ord("G")] = 2
    BASE_LUT[ord("T")] = 3

    @classmethod
    def revcomp(cls, seq: str) -> str:
        """[EN] Reverse complement of a DNA sequence. | [RU] Обратно-комплементарная цепь ДНК."""
        return seq.translate(cls.COMP_TABLE)[::-1]

    @classmethod
    def count_mismatches_iupac(cls, primer_part: str, genome_part: str, max_mm: int) -> int:
        """[EN] Counts mismatches allowing IUPAC ambiguity codes in primers.
           [RU] Считает несовпадения с поддержкой вырожденных кодов IUPAC в праймерах."""
        if len(primer_part) != len(genome_part):
            return 999
        mm = 0
        for pb, gb in zip(primer_part, genome_part):
            if pb == gb:
                continue
            allowed = cls.IUPAC_MAP.get(pb)
            if not allowed or gb not in allowed:
                mm += 1
                if mm > max_mm:
                    return mm
        return mm

    @classmethod
    def encode_seed(cls, seed_str: str) -> Optional[int]:
        """[EN] Encodes an ACGT k-mer into a 2-bit integer. | [RU] Кодирует ACGT k-мер в 2-битное число."""
        val = 0
        for ch in seed_str:
            b = int(cls.BASE_LUT[ord(ch)])
            if b >= 4:
                return None
            val = (val << 2) | b
        return val

    @classmethod
    def expand_iupac_seed(cls, seed_str: str, max_exp: int = 32) -> List[int]:
        """[EN] Expands degenerate IUPAC bases in 3'-seed into integer codes.
           [RU] Раскрывает вырожденные коды IUPAC в 3'-сиде в набор 2-битных кодов."""
        opts = [""]
        for ch in seed_str:
            bases = sorted(cls.IUPAC_MAP.get(ch, set()))
            if not bases:
                return []
            opts = [o + b for o in opts for b in bases]
            if len(opts) > max_exp:
                return []
        out = []
        for o in opts:
            code = cls.encode_seed(o)
            if code is not None:
                out.append(code)
        return out

    @staticmethod
    def find_ssr_tracts(
        seq_nogap: str,
        min_motif: int = 2,
        max_motif: int = 6,
        min_reps: int = 3,
        min_bp: int = 6,
    ) -> List[Tuple[int, int, str, int]]:
        """
        [EN] Finds non-overlapping perfect tandem repeats (motif 2–6 bp, non-homopolymer).
             Returns list of (start_0b, end_0b, motif, repeat_count).
        [RU] Находит неперекрывающиеся идеальные тандемные повторы (мотив 2–6 п.н.,
             без гомополимеров). Возвращает список (start_0b, end_0b, мотив, число_повторов).
        """
        raw: List[Tuple[int, int, str, int]] = []
        for k in range(min_motif, max_motif + 1):
            pat = re.compile(rf"(([ACGT]{{{k}}})\2{{{min_reps - 1},}})")
            for m in pat.finditer(seq_nogap):
                mot = m.group(2)
                if len(set(mot)) == 1:
                    continue
                if k in (4, 6) and mot == mot[:2] * (k // 2):
                    continue
                if k == 6 and mot == mot[:3] * 2:
                    continue
                s, e = m.span()
                if (e - s) >= min_bp:
                    raw.append((s, e, mot, (e - s) // k))
        raw.sort(key=lambda x: (-(x[1] - x[0]), x[0]))
        tracts: List[Tuple[int, int, str, int]] = []
        for s, e, mot, reps in raw:
            if not any(not (e <= ts or s >= te) for ts, te, _, _ in tracts):
                tracts.append((s, e, mot, reps))
        tracts.sort(key=lambda x: x[0])
        return tracts

    @staticmethod
    def map_ungapped_to_aligned(aln_seq: str, ug_s: int, ug_e: int) -> Tuple[Optional[int], Optional[int]]:
        """[EN] Maps ungapped [ug_s, ug_e) interval to gapped alignment coordinates.
           [RU] Переводит координаты [ug_s, ug_e) без гэпов в координаты выравнивания."""
        ug_i = 0
        a_s, a_e = None, None
        for ai, ch in enumerate(aln_seq):
            if ch != "-":
                if ug_i == ug_s:
                    a_s = ai
                ug_i += 1
                if ug_i == ug_e:
                    a_e = ai + 1
                    break
        return a_s, a_e

    @staticmethod
    def detect_mafft_binary(explicit_path: Optional[str] = None) -> Optional[str]:
        """[EN] Locates the MAFFT executable if installed. | [RU] Ищет исполняемый файл MAFFT."""
        candidates = [
            explicit_path,
            shutil.which("mafft"),
            "/opt/homebrew/bin/mafft",
            "/usr/local/bin/mafft",
            "/usr/bin/mafft",
        ]
        for c in candidates:
            if c and os.path.isfile(c):
                return c
        return None

    @staticmethod
    def nw_affine_pair(
        s1: str,
        s2: str,
        match: int = 2,
        mismatch: int = -3,
        gap_open: int = -4,
        gap_ext: int = -1,
    ) -> Tuple[str, str]:
        """
        [EN] Built-in affine-gap Needleman-Wunsch pairwise aligner (fallback when MAFFT is absent).
        [RU] Встроенное парное выравнивание Needleman-Wunsch с аффинным штрафом за гэп
             (резервный режим, если MAFFT не установлен в системе).
        """
        if s1 == s2:
            return s1, s2
        n1, n2 = len(s1), len(s2)
        if n1 == n2 and sum(a != b for a, b in zip(s1, s2)) <= 2:
            return s1, s2

        pref = 0
        lim = min(n1, n2)
        while pref < lim and s1[pref] == s2[pref]:
            pref += 1
        suff = 0
        while suff < (lim - pref) and s1[n1 - 1 - suff] == s2[n2 - 1 - suff]:
            suff += 1

        p_keep = max(0, pref - 6)
        s_keep = max(0, suff - 6)
        sub1 = s1[p_keep : n1 - s_keep]
        sub2 = s2[p_keep : n2 - s_keep]

        m, n = len(sub1), len(sub2)
        NEG = -10**9
        M = [[NEG] * (n + 1) for _ in range(m + 1)]
        X = [[NEG] * (n + 1) for _ in range(m + 1)]
        Y = [[NEG] * (n + 1) for _ in range(m + 1)]
        tbM = [[0] * (n + 1) for _ in range(m + 1)]
        tbX = [[0] * (n + 1) for _ in range(m + 1)]
        tbY = [[0] * (n + 1) for _ in range(m + 1)]

        M[0][0] = 0
        for i in range(1, m + 1):
            X[i][0] = gap_open + (i - 1) * gap_ext
            tbX[i][0] = 1
        for j in range(1, n + 1):
            Y[0][j] = gap_open + (j - 1) * gap_ext
            tbY[0][j] = 2

        for i in range(1, m + 1):
            c1 = sub1[i - 1]
            Mi, Mi1 = M[i], M[i - 1]
            Xi, Xi1 = X[i], X[i - 1]
            Yi, Yi1 = Y[i], Y[i - 1]
            tMi, tXi, tYi = tbM[i], tbX[i], tbY[i]
            for j in range(1, n + 1):
                sc = match if c1 == sub2[j - 1] else mismatch
                v0, v1, v2 = Mi1[j - 1], Xi1[j - 1], Yi1[j - 1]
                if v0 >= v1 and v0 >= v2:
                    Mi[j] = v0 + sc; tMi[j] = 0
                elif v1 >= v2:
                    Mi[j] = v1 + sc; tMi[j] = 1
                else:
                    Mi[j] = v2 + sc; tMi[j] = 2

                o_m, e_x, o_y = Mi1[j] + gap_open, Xi1[j] + gap_ext, Yi1[j] + gap_open
                if e_x >= o_m and e_x >= o_y:
                    Xi[j] = e_x; tXi[j] = 1
                elif o_m >= o_y:
                    Xi[j] = o_m; tXi[j] = 0
                else:
                    Xi[j] = o_y; tXi[j] = 2

                o_m2, e_y, o_x = Mi[j - 1] + gap_open, Yi[j - 1] + gap_ext, Xi[j - 1] + gap_open
                if e_y >= o_m2 and e_y >= o_x:
                    Yi[j] = e_y; tYi[j] = 2
                elif o_m2 >= o_x:
                    Yi[j] = o_m2; tYi[j] = 0
                else:
                    Yi[j] = o_x; tYi[j] = 1

        best_vals = (M[m][n], X[m][n], Y[m][n])
        state = max(range(3), key=lambda k: best_vals[k])
        i, j = m, n
        a1, a2 = [], []
        while i > 0 or j > 0:
            if state == 0:
                prev = tbM[i][j]; a1.append(sub1[i - 1]); a2.append(sub2[j - 1]); i -= 1; j -= 1; state = prev
            elif state == 1:
                prev = tbX[i][j]; a1.append(sub1[i - 1]); a2.append("-"); i -= 1; state = prev
            else:
                prev = tbY[i][j]; a1.append("-"); a2.append(sub2[j - 1]); j -= 1; state = prev

        return (
            s1[:p_keep] + "".join(reversed(a1)) + (s1[n1 - s_keep:] if s_keep else ""),
            s2[:p_keep] + "".join(reversed(a2)) + (s2[n2 - s_keep:] if s_keep else ""),
        )

    @classmethod
    def align_sequences(
        cls,
        named_seqs: List[Tuple[str, str]],
        mafft_bin: Optional[str] = None,
    ) -> List[Tuple[str, str]]:
        """
        [EN] Aligns N sequences using MAFFT (--localpair --maxiterate 1000) if available,
             or falls back to star-alignment against the majority/longest sequence via affine NW.
        [RU] Выравнивает N последовательностей через MAFFT (--localpair --maxiterate 1000),
             либо использует встроенное выравнивание относительно референсной копии.
        """
        if len(named_seqs) <= 1:
            return list(named_seqs)

        if mafft_bin and os.path.isfile(mafft_bin):
            with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False, encoding="utf-8") as tf:
                in_fa = tf.name
                for nm, sq in named_seqs:
                    tf.write(f">{nm}\n{sq}\n")
            try:
                res = subprocess.run(
                    [mafft_bin, "--localpair", "--maxiterate", "1000", "--quiet", in_fa],
                    capture_output=True, text=True, check=True,
                )
                aln: List[Tuple[str, str]] = []
                cid, buf = None, []
                for line in res.stdout.splitlines():
                    if line.startswith(">"):
                        if cid is not None:
                            aln.append((cid, "".join(buf).upper()))
                        cid = line[1:].strip().split()[0]
                        buf = []
                    elif line.strip():
                        buf.append(line.strip())
                if cid is not None:
                    aln.append((cid, "".join(buf).upper()))
                if len(aln) == len(named_seqs):
                    return aln
            finally:
                if os.path.exists(in_fa):
                    os.remove(in_fa)

        # Fallback: align each unique sequence to the most frequent / longest anchor sequence
        freq = Counter(sq for _, sq in named_seqs)
        anchor = sorted(freq.keys(), key=lambda s: (-freq[s], -len(s)))[0]
        pair_cache: Dict[str, Tuple[str, str]] = {anchor: (anchor, anchor)}
        for sq in freq:
            if sq != anchor:
                pair_cache[sq] = cls.nw_affine_pair(anchor, sq)

        # Merge insertions into anchor onto a common coordinate grid
        ins_after = [0] * (len(anchor) + 1)
        for sq, (a_anc, _) in pair_cache.items():
            anc_idx = 0
            cur_ins = 0
            for ch in a_anc:
                if ch == "-":
                    cur_ins += 1
                else:
                    if cur_ins > ins_after[anc_idx]:
                        ins_after[anc_idx] = cur_ins
                    cur_ins = 0
                    anc_idx += 1
            if cur_ins > ins_after[anc_idx]:
                ins_after[anc_idx] = cur_ins

        aligned_out: List[Tuple[str, str]] = []
        for nm, sq in named_seqs:
            a_anc, a_q = pair_cache[sq]
            # Group query bases by anchor slot
            slots: List[List[str]] = [[] for _ in range(len(anchor) + 1)]
            anc_bases: List[str] = [""] * len(anchor)
            anc_idx = 0
            for ca, cq in zip(a_anc, a_q):
                if ca == "-":
                    slots[anc_idx].append(cq)
                else:
                    anc_bases[anc_idx] = cq
                    anc_idx += 1
            merged = []
            for k in range(len(anchor)):
                ins_chars = slots[k]
                merged.extend(ins_chars)
                merged.extend(["-"] * (ins_after[k] - len(ins_chars)))
                merged.append(anc_bases[k])
            ins_end = slots[len(anchor)]
            merged.extend(ins_end)
            merged.extend(["-"] * (ins_after[len(anchor)] - len(ins_end)))
            aligned_out.append((nm, "".join(merged)))
        return aligned_out


# ==============================================================================
# 3. FLEXIBLE INPUT LOADER / УНИВЕРСАЛЬНЫЙ ЗАГРУЗЧИК ДАННЫХ
# ==============================================================================
class InputLoader:
    """
    [EN] Loads arbitrary numbers of primers, whole-genome assemblies, and optional
         reference sequences from tables, directories, or explicit file lists.
    [RU] Загружает произвольное количество праймеров, полногеномных сборок и
         опциональных референсных последовательностей из таблиц, папок или списков.
    """
    VALID_FASTA_EXTS = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")

    @staticmethod
    def load_markers(
        source: str | pd.DataFrame | List[MarkerSpec],
        sheet_name: Optional[str] = None,
        marker_ids: Optional[Sequence[str]] = None,
        min_seed_len: int = 10,
    ) -> List[MarkerSpec]:
        """
        [EN] Loads markers from a TSV/CSV/XLSX file, DataFrame, or list of MarkerSpec.
             Optional `marker_ids` filters to a specific subset of N markers.
        [RU] Загружает маркеры из TSV/CSV/XLSX файла, DataFrame или списка MarkerSpec.
             Параметр `marker_ids` позволяет выбрать конкретное подмножество из N маркеров.
        """
        if isinstance(source, list):
            markers = list(source)
        else:
            if isinstance(source, pd.DataFrame):
                df = source.copy()
            elif str(source).lower().endswith(".xlsx"):
                xls = pd.ExcelFile(source)
                sh = sheet_name or next(
                    (s for s in xls.sheet_names if any(k in s.lower() for k in ("master", "clean", "luna", "marker", "primer"))),
                    xls.sheet_names[0],
                )
                df = pd.read_excel(source, sheet_name=sh)
            else:
                sep = "\t" if str(source).lower().endswith((".tsv", ".txt")) else ","
                df = pd.read_csv(source, sep=sep)

            id_col = next((c for c in ("ID", "Marker_ID", "LuNA_ID", "Marker", "Name") if c in df.columns), df.columns[0])
            f_col = next(
                (c for c in df.columns if c in ("F_Primer", "Left_Primer", "Forward_Primer", "F", "Forward")
                 or "f_primer" in c.lower() or "left_primer" in c.lower()),
                None,
            )
            r_col = next(
                (c for c in df.columns if c in ("R_Primer", "Right_Primer", "Reverse_Primer", "R", "Reverse")
                 or "r_primer" in c.lower() or "right_primer" in c.lower()),
                None,
            )
            if not f_col or not r_col:
                raise ValueError(
                    f"[EN] Primer columns not found in columns: {list(df.columns)}\n"
                    f"[RU] Колонки праймеров не найдены среди: {list(df.columns)}"
                )

            mot_col = next((c for c in df.columns if "motif" in c.lower()), None)
            ref_col = next((c for c in df.columns if "reference" in c.lower() or "series" in c.lower() or "source" in c.lower()), None)

            markers = []
            seen = set()
            for _, row in df.iterrows():
                mid = str(row[id_col]).strip()
                fp = re.sub(r"\s+", "", str(row[f_col]).strip().upper())
                rp = re.sub(r"\s+", "", str(row[r_col]).strip().upper())
                if not mid or mid.lower() == "nan" or mid in seen:
                    continue
                if len(fp) < min_seed_len or len(rp) < min_seed_len:
                    continue
                seen.add(mid)
                markers.append(
                    MarkerSpec(
                        marker_id=mid,
                        f_primer=fp,
                        r_primer=rp,
                        motif=str(row[mot_col]).strip() if mot_col and pd.notna(row[mot_col]) else "-",
                        reference=str(row[ref_col]).strip() if ref_col and pd.notna(row[ref_col]) else "-",
                    )
                )

        if marker_ids is not None:
            want = {m.strip().lower() for m in marker_ids}
            markers = [m for m in markers if m.marker_id.lower() in want]
        return markers

    @classmethod
    def load_genomes(
        cls,
        genomes_dir: Optional[str] = None,
        genome_files: Optional[Sequence[str]] = None,
        genome_manifest: Optional[str] = None,
        alias_rules: Optional[List[Tuple[str, str]]] = None,
        min_size_bytes: int = 1_000_000,
        max_genomes: Optional[int] = None,
    ) -> List[GenomeAssembly]:
        """
        [EN] Loads N whole-genome assemblies from:
               - `genome_manifest` (TSV/CSV/XLSX with Name & Path columns), OR
               - `genome_files` (explicit list of FASTA file paths), OR
               - `genomes_dir` (recursive directory scan for FASTA assemblies).
             Optional `max_genomes` caps the number of assemblies loaded.
        [RU] Загружает N полногеномных сборок из:
               - `genome_manifest` (таблица TSV/CSV/XLSX с колонками Name и Path), ИЛИ
               - `genome_files` (явный список путей к FASTA-файлам), ИЛИ
               - `genomes_dir` (рекурсивный поиск сборок в папке).
             Параметр `max_genomes` позволяет ограничить число загружаемых геномов.
        """
        assemblies: Dict[str, GenomeAssembly] = {}

        def resolve_name(filepath: str) -> str:
            if alias_rules:
                low_full = filepath.lower()
                for key, alias in alias_rules:
                    if key.lower() in low_full:
                        return alias
            base = os.path.basename(filepath)
            return re.sub(r"\.(fna|fa|fasta)(\.gz)?$", "", base, flags=re.IGNORECASE)

        if genome_manifest and os.path.isfile(genome_manifest):
            sep = "\t" if genome_manifest.lower().endswith((".tsv", ".txt")) else ","
            df_m = pd.read_excel(genome_manifest) if genome_manifest.lower().endswith(".xlsx") else pd.read_csv(genome_manifest, sep=sep)
            name_col = next((c for c in ("Name", "Genome", "Assembly", "ID") if c in df_m.columns), df_m.columns[0])
            path_col = next((c for c in ("Path", "File", "Fasta", "FASTA") if c in df_m.columns), df_m.columns[1])
            for _, r in df_m.iterrows():
                nm = str(r[name_col]).strip()
                fp = str(r[path_col]).strip()
                if nm and os.path.isfile(fp):
                    assemblies[nm] = GenomeAssembly(name=nm, fasta_path=os.path.abspath(fp))

        elif genome_files:
            for fp in genome_files:
                if os.path.isfile(fp):
                    nm = resolve_name(fp)
                    assemblies[nm] = GenomeAssembly(name=nm, fasta_path=os.path.abspath(fp))

        elif genomes_dir and os.path.exists(genomes_dir):
            for cur, dirs, files in os.walk(genomes_dir):
                dirs[:] = [d for d in dirs if not d.startswith(".") and d not in ("__pycache__", "venv", ".venv")]
                for fn in sorted(files):
                    low = fn.lower()
                    full = os.path.join(cur, fn)
                    if fn.startswith(".") or "(1)" in fn or low.endswith((".fai", ".fxi", ".gzi")):
                        continue
                    if not low.endswith(cls.VALID_FASTA_EXTS):
                        continue
                    if os.path.getsize(full) < min_size_bytes:
                        continue
                    nm = resolve_name(full)
                    if nm not in assemblies or (assemblies[nm].fasta_path.endswith(".gz") and not full.endswith(".gz")):
                        assemblies[nm] = GenomeAssembly(name=nm, fasta_path=os.path.abspath(full))

        ordered = [assemblies[k] for k in sorted(assemblies.keys())]
        if max_genomes is not None:
            ordered = ordered[:max_genomes]
        return ordered

    @classmethod
    def load_reference_sequences(
        cls,
        fasta_sources: Sequence[str],
        default_marker_id: Optional[str] = None,
    ) -> List[ReferenceSequence]:
        """
        [EN] Loads N external FASTA sequences (e.g. reference clones, GenBank entries,
             or pre-extracted amplicons) from one or more FASTA files or directories.
        [RU] Загружает N внешних FASTA-последовательностей (референсные клоны, записи
             GenBank или готовые ампликоны) из одного или нескольких файлов/папок.
        """
        files: List[str] = []
        for src in fasta_sources:
            if os.path.isfile(src):
                files.append(src)
            elif os.path.isdir(src):
                for fn in sorted(os.listdir(src)):
                    if fn.lower().endswith(cls.VALID_FASTA_EXTS):
                        files.append(os.path.join(src, fn))

        refs: List[ReferenceSequence] = []
        for fp in files:
            opener = gzip.open if fp.lower().endswith(".gz") else open
            cid, desc, buf = None, "", []
            with opener(fp, "rt", encoding="utf-8", errors="ignore") as fh:
                for line in fh:
                    if line.startswith(">"):
                        if cid is not None and buf:
                            refs.append(ReferenceSequence(
                                seq_id=cid,
                                sequence="".join(buf).upper(),
                                marker_id=default_marker_id,
                                description=desc,
                            ))
                        parts = line[1:].strip().split(None, 1)
                        cid = parts[0]
                        desc = parts[1] if len(parts) > 1 else ""
                        buf = []
                    elif line.strip():
                        buf.append(line.strip())
                if cid is not None and buf:
                    refs.append(ReferenceSequence(
                        seq_id=cid,
                        sequence="".join(buf).upper(),
                        marker_id=default_marker_id,
                        description=desc,
                    ))
        return refs


# ==============================================================================
# 4. VECTORIZED IN SILICO PCR SCANNER / ВЕКТОРИЗОВАННЫЙ IN SILICO ПЦР-СКАНЕР
# ==============================================================================
def _genome_scan_worker(args: Tuple[GenomeAssembly, List[MarkerSpec], AuditConfig]) -> Tuple[str, int, List[AmpliconHit]]:
    """
    [EN] Worker process: scans all chromosomes/contigs of one genome assembly in a single pass
         using a 2-bit 3'-seed lookup table (LUT).
    [RU] Рабочий процесс: сканирует все хромосомы/контиги одной геномной сборки за один проход
         с помощью 2-битной таблицы поиска 3'-сидов (LUT).
    """
    genome, markers, cfg = args
    seed_len = cfg.seed_len
    lut = np.zeros(1 << (2 * seed_len), dtype=np.bool_)
    seed_index: Dict[int, List[Tuple[str, str, str, str, str]]] = defaultdict(list)

    for m in markers:
        fp, rp = m.f_primer, m.r_primer
        f_rc, r_rc = SequenceUtils.revcomp(fp), SequenceUtils.revcomp(rp)

        # Forward strand (+): F (5'->3') ... R_rc (5'->3')
        f_sd, f_5 = fp[-seed_len:], fp[:-seed_len]
        r_sd_p, r_5_p = r_rc[:seed_len], r_rc[seed_len:]
        for code in SequenceUtils.expand_iupac_seed(f_sd):
            lut[code] = True
            seed_index[code].append((m.marker_id, "+", f_5, r_sd_p, r_5_p))

        # Reverse strand (-): R (5'->3') ... F_rc (5'->3')
        r_sd, r_5 = rp[-seed_len:], rp[:-seed_len]
        f_sd_m, f_5_m = f_rc[:seed_len], f_rc[seed_len:]
        for code in SequenceUtils.expand_iupac_seed(r_sd):
            lut[code] = True
            seed_index[code].append((m.marker_id, "-", r_5, f_sd_m, f_5_m))

    mask = (1 << (2 * seed_len)) - 1
    chunk_bp = cfg.chunk_size_bp
    max_mm = max(cfg.max_mm_5prime, cfg.relaxed_mm_check)
    hits: List[AmpliconHit] = []
    n_chrs = 0

    def scan_chromosome(chr_id: str, seq: str) -> None:
        n = len(seq)
        if n < cfg.min_amplicon_bp:
            return
        raw_bytes = np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)
        for off in range(0, n - seed_len + 1, chunk_bp):
            end_c = min(n, off + chunk_bp + seed_len - 1)
            sub_arr = SequenceUtils.BASE_LUT[raw_bytes[off:end_c]]
            m_len = len(sub_arr)
            L = m_len - seed_len + 1
            if L <= 0:
                continue

            bad = (sub_arr >= 4).astype(np.int32)
            bad_cs = np.empty(m_len + 1, dtype=np.int32)
            bad_cs[0] = 0
            np.cumsum(bad, out=bad_cs[1:])
            win_ok = (bad_cs[seed_len:] - bad_cs[:-seed_len]) == 0

            codes = sub_arr[:L].astype(np.uint32)
            for k in range(1, seed_len):
                codes <<= 2
                codes |= sub_arr[k : L + k]
            codes &= mask

            hit_pos = np.flatnonzero(win_ok & lut[codes])
            for hp in hit_pos:
                pos = off + int(hp)
                code = int(codes[hp])
                for mid, strand, l5, r_sd, r5 in seed_index[code]:
                    st = pos - len(l5)
                    if st < 0:
                        continue
                    mm_l = SequenceUtils.count_mismatches_iupac(l5, seq[st:pos], max_mm)
                    if mm_l > max_mm:
                        continue
                    s_lim = min(n, st + cfg.max_amplicon_bp)
                    rp_i = seq.find(r_sd, pos + seed_len, s_lim)
                    while rp_i != -1:
                        en = rp_i + seed_len + len(r5)
                        amp_len = en - st
                        if en <= n and cfg.min_amplicon_bp <= amp_len <= cfg.max_amplicon_bp:
                            mm_r = SequenceUtils.count_mismatches_iupac(r5, seq[rp_i + seed_len : en], max_mm)
                            if mm_r <= max_mm:
                                mm_f, mm_r_out = (mm_l, mm_r) if strand == "+" else (mm_r, mm_l)
                                tier = (
                                    "Strict"
                                    if (mm_f <= cfg.max_mm_5prime and mm_r_out <= cfg.max_mm_5prime)
                                    else "Relaxed"
                                )
                                amp_seq = seq[st:en] if strand == "+" else SequenceUtils.revcomp(seq[st:en])
                                hits.append(
                                    AmpliconHit(
                                        genome_name=genome.name,
                                        marker_id=mid,
                                        chr_id=chr_id,
                                        start_1based=st + 1,
                                        end_1based=en,
                                        strand=strand,
                                        amplicon_bp=amp_len,
                                        mm_f=mm_f,
                                        mm_r=mm_r_out,
                                        tier=tier,
                                        sequence=amp_seq,
                                    )
                                )
                        rp_i = seq.find(r_sd, rp_i + 1, s_lim)

    opener = gzip.open if genome.fasta_path.lower().endswith(".gz") else open
    cur_id, chunks = None, []
    with opener(genome.fasta_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_id is not None and chunks:
                    n_chrs += 1
                    scan_chromosome(cur_id, "".join(chunks).upper())
                cur_id = line[1:].strip().split()[0]
                chunks = []
            else:
                s = line.strip()
                if s:
                    chunks.append(s)
        if cur_id is not None and chunks:
            n_chrs += 1
            scan_chromosome(cur_id, "".join(chunks).upper())

    return genome.name, n_chrs, hits


class InSilicoPCRScanner:
    """
    [EN] Orchestrates parallel in silico PCR across all input genome assemblies with caching.
    [RU] Управляет параллельным in silico ПЦР по всем геномным сборкам с кешированием.
    """
    def __init__(self, config: AuditConfig):
        self.cfg = config

    def scan(
        self,
        markers: List[MarkerSpec],
        genomes: List[GenomeAssembly],
        cache_path: Optional[str] = None,
    ) -> List[AmpliconHit]:
        if self.cfg.use_cache and cache_path and os.path.isfile(cache_path):
            with gzip.open(cache_path, "rt", encoding="utf-8") as fh:
                raw_list = json.load(fh)
            wanted_m = {m.marker_id for m in markers}
            wanted_g = {g.name for g in genomes}
            hits = [
                AmpliconHit(**item)
                for item in raw_list
                if item["marker_id"] in wanted_m and item["genome_name"] in wanted_g
            ]
            if hits:
                return hits

        workers = self.cfg.max_workers or max(1, min(6, (os.cpu_count() or 4) - 1))
        tasks = [(g, markers, self.cfg) for g in genomes]
        all_hits: List[AmpliconHit] = []

        if workers == 1 or len(tasks) == 1:
            for t in tasks:
                gname, n_chrs, g_hits = _genome_scan_worker(t)
                all_hits.extend(g_hits)
                self._log_genome(gname, n_chrs, g_hits)
        else:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                futs = {ex.submit(_genome_scan_worker, t): t[0].name for t in tasks}
                for fut in as_completed(futs):
                    gname, n_chrs, g_hits = fut.result()
                    all_hits.extend(g_hits)
                    self._log_genome(gname, n_chrs, g_hits)

        if self.cfg.use_cache and cache_path:
            os.makedirs(os.path.dirname(os.path.abspath(cache_path)), exist_ok=True)
            with gzip.open(cache_path, "wt", encoding="utf-8") as fh:
                json.dump([h.__dict__ for h in all_hits], fh)

        return all_hits

    def _log_genome(self, gname: str, n_chrs: int, g_hits: List[AmpliconHit]) -> None:
        strict_m = len({h.marker_id for h in g_hits if h.tier == "Strict"})
        if self.cfg.lang == "ru":
            print(f"  [OK] {gname:18s} | хром./контигов: {n_chrs:5d} | сработало маркеров: {strict_m}")
        elif self.cfg.lang == "en":
            print(f"  [OK] {gname:18s} | chr/contigs: {n_chrs:5d} | amplified markers: {strict_m}")
        else:
            print(f"  [OK] {gname:18s} | chr/contigs: {n_chrs:5d} | amplified / сработало: {strict_m}")


# ==============================================================================
# 5. POPULATION & DISCRIMINATION METRICS / ПОПУЛЯЦИОННЫЕ МЕТРИКИ И PI
# ==============================================================================
class PopulationMetricsCalculator:
    """
    [EN] Computes Call Rate, copy number, Na, He, PIC (Botstein et al., 1980),
         PI_hom (self-pollinating), and PI_HW (Hardy-Weinberg) across N genomes.
    [RU] Вычисляет Call Rate, копийность, Na, He, PIC (Botstein et al., 1980),
         PI_hom (для самоопылителей) и PI_HW (Харди-Вайнберга) на выборке из N геномов.
    """
    @staticmethod
    def compute_marker_table(
        markers: List[MarkerSpec],
        genomes: List[GenomeAssembly],
        hits: List[AmpliconHit],
    ) -> pd.DataFrame:
        n_g = len(genomes)
        g_names = [g.name for g in genomes]
        by_mg: Dict[Tuple[str, str], List[AmpliconHit]] = defaultdict(list)
        for h in hits:
            if h.tier == "Strict":
                by_mg[(h.marker_id, h.genome_name)].append(h)

        rows = []
        for m in markers:
            mid = m.marker_id
            counts = [len(by_mg[(mid, gn)]) for gn in g_names]
            n_amp = sum(1 for c in counts if c >= 1)
            max_cp = max(counts) if counts else 0
            call_rate = (n_amp / n_g * 100.0) if n_g > 0 else 0.0

            # Primary allele size per amplified genome (shortest amplicon if paralogous)
            alleles: List[int] = []
            for gn in g_names:
                gh = by_mg[(mid, gn)]
                if gh:
                    alleles.append(min(x.amplicon_bp for x in gh))

            if not alleles:
                na, he, pic, pi_hom, pi_hw, size_rng = 0, 0.0, 0.0, 1.0, 1.0, "-"
            else:
                freq_c = Counter(alleles)
                na = len(freq_c)
                tot = float(len(alleles))
                ps = [cnt / tot for cnt in freq_c.values()]
                sum_p2 = sum(p * p for p in ps)
                he = 1.0 - sum_p2
                sum_2p2q2 = sum(
                    2.0 * (ps[i] ** 2) * (ps[j] ** 2)
                    for i in range(len(ps))
                    for j in range(i + 1, len(ps))
                )
                pic = max(0.0, 1.0 - sum_p2 - sum_2p2q2)
                pi_hom = sum_p2
                pi_hw = sum(p ** 4 for p in ps) + sum(
                    (2.0 * ps[i] * ps[j]) ** 2
                    for i in range(len(ps))
                    for j in range(i + 1, len(ps))
                )
                mn, mx = min(alleles), max(alleles)
                size_rng = f"{mn}" if mn == mx else f"{mn}-{mx}"

            if n_amp == 0:
                cp_status = "Unmapped (0 hits)"
            elif max_cp == 1:
                cp_status = "Single-Locus"
            else:
                cp_status = f"Paralog (max {max_cp})"

            rows.append({
                "Marker_ID": mid,
                "Motif": m.motif,
                "Reference": m.reference,
                "Amplified_Genomes": n_amp,
                "Total_Genomes": n_g,
                "Call_Rate_Pct": round(call_rate, 2),
                "Max_Copies": max_cp,
                "Copy_Status": cp_status,
                "Na": na,
                "He": round(he, 4),
                "PIC": round(pic, 4),
                "PI_hom": pi_hom,
                "PI_HW": pi_hw,
                "Size_Range_bp": size_rng,
            })
        return pd.DataFrame(rows)


# ==============================================================================
# 6. MECHANISTIC SIZE HOMOPLASY CLASSIFIER / КЛАССИФИКАТОР ГОМОПЛАЗИИ
# ==============================================================================
class HomoplasyClassifier:
    """
    [EN] Aligns equal-length alleles (via MAFFT or built-in affine NW) and classifies
         size homoplasy into Type 1 (indel compensation), Type 2 (compound motif shift),
         and Type 3 (intra-repeat / flanking SNPs without indels).
    [RU] Выравнивает равновеликие аллели (через MAFFT или встроенный аффинный NW) и
         классифицирует размерную гомоплазию на Type 1 (индел-компенсация), Type 2
         (сдвиг составного мотива) и Type 3 (внутриповторные / фланкирующие SNP).
    """
    def __init__(self, config: AuditConfig):
        self.cfg = config
        self.mafft_bin = (
            SequenceUtils.detect_mafft_binary(config.mafft_bin)
            if config.use_mafft
            else None
        )

    @staticmethod
    def _is_tandem_unit(subseq: str) -> Optional[str]:
        s = subseq.upper()
        L = len(s)
        for k in range(2, min(7, L + 1)):
            if L % k == 0:
                unit = s[:k]
                if len(set(unit)) > 1 and unit * (L // k) == s:
                    return unit
        return None

    def classify_pair(
        self,
        aln_s1: str,
        aln_s2: str,
        lf: int = 20,
        lr: int = 20,
    ) -> Dict[str, Any]:
        L_aln = len(aln_s1)
        u1, u2 = aln_s1.replace("-", ""), aln_s2.replace("-", "")
        gaps_1, gaps_2, snp_cols = [], [], []

        c = 0
        while c < L_aln:
            b1, b2 = aln_s1[c], aln_s2[c]
            if b1 == "-" and b2 != "-":
                s = c
                while c < L_aln and aln_s1[c] == "-" and aln_s2[c] != "-":
                    c += 1
                gaps_1.append((s, c, c - s, aln_s2[s:c]))
            elif b2 == "-" and b1 != "-":
                s = c
                while c < L_aln and aln_s2[c] == "-" and aln_s1[c] != "-":
                    c += 1
                gaps_2.append((s, c, c - s, aln_s1[s:c]))
            else:
                if b1 != b2 and b1 != "-" and b2 != "-":
                    snp_cols.append(c)
                c += 1

        tracts1 = [t for t in SequenceUtils.find_ssr_tracts(u1) if t[0] >= max(0, lf - 2) and t[1] <= len(u1) - max(0, lr - 2)]
        tracts2 = [t for t in SequenceUtils.find_ssr_tracts(u2) if t[0] >= max(0, lf - 2) and t[1] <= len(u2) - max(0, lr - 2)]
        aln_t1 = [(SequenceUtils.map_ungapped_to_aligned(aln_s1, s, e), mot, reps) for s, e, mot, reps in tracts1]
        aln_t2 = [(SequenceUtils.map_ungapped_to_aligned(aln_s2, s, e), mot, reps) for s, e, mot, reps in tracts2]

        def gap_in_ssr(gs: int, ge: int, gseq: str, aln_tracts: list, host_aln: str):
            for (ts, te), mot, reps in aln_tracts:
                if ts is None or te is None:
                    continue
                if not (ge < ts - 1 or gs > te + 1):
                    cyc = mot + mot
                    if len(gseq) >= len(mot) and any(
                        gseq[i : i + len(mot)] in cyc for i in range(0, len(gseq) - len(mot) + 1)
                    ):
                        return (ts, te, mot, reps)
            um = self._is_tandem_unit(gseq)
            if um:
                ctx = host_aln[max(0, gs - 12) : min(len(host_aln), ge + 12)].replace("-", "")
                if (um * 3 in ctx) or (len(gseq) >= 2 * len(um) and (um * 2 in ctx)):
                    return (gs, ge, um, ctx.count(um))
            return None

        # 1. TYPE 1: Reciprocal opposite indel blocks ('-' in H1 AND '-' in H2)
        if gaps_1 and gaps_2:
            tot1 = sum(g[2] for g in gaps_1)
            tot2 = sum(g[2] for g in gaps_2)
            if tot1 == tot2 and tot1 >= self.cfg.min_indel_bp:
                ssr_b, flk_b = [], []
                for gs, ge, gl, gseq in gaps_1:
                    ov = gap_in_ssr(gs, ge, gseq, aln_t2, aln_s2)
                    (ssr_b if ov else flk_b).append(("H1", gs, ge, gl, gseq, ov))
                for gs, ge, gl, gseq in gaps_2:
                    ov = gap_in_ssr(gs, ge, gseq, aln_t1, aln_s1)
                    (ssr_b if ov else flk_b).append(("H2", gs, ge, gl, gseq, ov))

                # Check SSR <-> Flank compensation
                best_sf = None
                for sb in ssr_b:
                    for fb in flk_b:
                        if sb[0] != fb[0]:
                            dist = max(0, max(sb[1], fb[1]) - min(sb[2], fb[2]))
                            if dist >= 2:
                                if best_sf is None or sb[3] > best_sf[0][3]:
                                    best_sf = (sb, fb, dist)
                if best_sf is not None:
                    sb, fb, dist = best_sf
                    mot = sb[5][2]
                    c1 = aln_s1[max(0, sb[5][0] - 2) : min(L_aln, sb[5][1] + 2)].replace("-", "")
                    c2 = aln_s2[max(0, sb[5][0] - 2) : min(L_aln, sb[5][1] + 2)].replace("-", "")
                    r1 = max([len(m.group(0)) // len(mot) for m in re.finditer(rf"(?:{re.escape(mot)})+", c1)] + [0])
                    r2 = max([len(m.group(0)) // len(mot) for m in re.finditer(rf"(?:{re.escape(mot)})+", c2)] + [0])
                    return {
                        "category": "TRUE_Type1_SSR_Flank_Indel_Comp",
                        "delta_bp": tot1,
                        "ssr_motif": mot,
                        "h1_reps": r1,
                        "h2_reps": r2,
                        "ssr_gap_block": f"{sb[1]+1}-{sb[2]} ({sb[3]}bp, {sb[0]})",
                        "flank_gap_block": f"{fb[1]+1}-{fb[2]} ({fb[3]}bp, {fb[0]})",
                        "ssr_gap_span": (sb[1], sb[2]),
                        "flank_gap_span": (fb[1], fb[2]),
                        "dist_between_bp": dist,
                        "n_snps": len(snp_cols),
                    }

                # Check Dual-SSR compensation (SSR1 on H1 <-> SSR2 on H2, like Lu458)
                best_ss = None
                for i in range(len(ssr_b)):
                    for j in range(i + 1, len(ssr_b)):
                        if ssr_b[i][0] != ssr_b[j][0]:
                            dist = max(0, max(ssr_b[i][1], ssr_b[j][1]) - min(ssr_b[i][2], ssr_b[j][2]))
                            if dist >= 2:
                                best_ss = (ssr_b[i], ssr_b[j], dist)
                                break
                if best_ss is not None:
                    sb1, sb2, dist = best_ss
                    return {
                        "category": "TRUE_Type1_Dual_SSR_Indel_Comp",
                        "delta_bp": tot1,
                        "ssr_motif": f"{sb1[5][2]}+{sb2[5][2]}",
                        "h1_reps": sb1[5][3],
                        "h2_reps": sb2[5][3],
                        "ssr_gap_block": f"{sb1[1]+1}-{sb1[2]} ({sb1[3]}bp, {sb1[0]})",
                        "flank_gap_block": f"{sb2[1]+1}-{sb2[2]} ({sb2[3]}bp, {sb2[0]})",
                        "ssr_gap_span": (sb1[1], sb1[2]),
                        "flank_gap_span": (sb2[1], sb2[2]),
                        "dist_between_bp": dist,
                        "n_snps": len(snp_cols),
                    }

                return {
                    "category": "TRUE_Type1_Flank_Flank_Indel_Comp",
                    "delta_bp": tot1,
                    "ssr_motif": "-",
                    "h1_reps": 0,
                    "h2_reps": 0,
                    "ssr_gap_block": "; ".join(f"{g[0]+1}-{g[1]}({g[2]}bp)" for g in gaps_1),
                    "flank_gap_block": "; ".join(f"{g[0]+1}-{g[1]}({g[2]}bp)" for g in gaps_2),
                    "ssr_gap_span": (gaps_1[0][0], gaps_1[0][1]),
                    "flank_gap_span": (gaps_2[0][0], gaps_2[0][1]),
                    "dist_between_bp": max(0, max(gaps_1[0][0], gaps_2[0][0]) - min(gaps_1[0][1], gaps_2[0][1])),
                    "n_snps": len(snp_cols),
                }

        # 2. TYPE 2: Compound motif boundary shift (no indels; SNP at junction of 2 adjacent SSRs)
        for a1 in tracts1:
            for b1 in tracts1:
                if a1[1] != b1[0] or a1[2] == b1[2]:
                    continue
                c_s, c_e = a1[0], b1[1]
                j_diffs = [
                    d for d in snp_cols
                    if a1[1] - max(len(a1[2]), len(b1[2])) <= d <= a1[1] + max(len(a1[2]), len(b1[2]))
                ]
                if not j_diffs:
                    continue
                for a2 in tracts2:
                    if a2[0] != c_s or a2[2] != a1[2]:
                        continue
                    for b2 in tracts2:
                        if b2[1] == c_e and b2[0] == a2[1] and b2[2] == b1[2]:
                            if a1[3] != a2[3] and b1[3] != b2[3]:
                                return {
                                    "category": "Type2_Compound_Motif_Shift",
                                    "delta_bp": abs(a1[1] - a2[1]),
                                    "ssr_motif": f"({a1[2]}){a1[3]}({b1[2]}){b1[3]} <-> ({a2[2]}){a2[3]}({b2[2]}){b2[3]}",
                                    "h1_reps": a1[3],
                                    "h2_reps": a2[3],
                                    "ssr_gap_block": "-",
                                    "flank_gap_block": "-",
                                    "ssr_gap_span": (c_s, c_e),
                                    "flank_gap_span": None,
                                    "dist_between_bp": 0,
                                    "n_snps": len(snp_cols),
                                }

        # 3. TYPE 3: Intra-repeat SNP (interrupted/collapsed repeat) vs Flanking SNP
        intra_snp = False
        for d in snp_cols:
            if any(ts <= d < te for ts, te, _, _ in tracts1) or any(ts <= d < te for ts, te, _, _ in tracts2):
                intra_snp = True
                break

        return {
            "category": "Type3_IntraRepeat_SNP" if intra_snp else "Type3_Flanking_SNP",
            "delta_bp": 0,
            "ssr_motif": tracts1[0][2] if tracts1 else "-",
            "h1_reps": tracts1[0][3] if tracts1 else 0,
            "h2_reps": tracts2[0][3] if tracts2 else 0,
            "ssr_gap_block": "-",
            "flank_gap_block": "-",
            "ssr_gap_span": (tracts1[0][0], tracts1[0][1]) if tracts1 else None,
            "flank_gap_span": None,
            "dist_between_bp": 0,
            "n_snps": len(snp_cols),
        }

    def analyze_markers(
        self,
        markers: List[MarkerSpec],
        genomes: List[GenomeAssembly],
        hits: List[AmpliconHit],
        ref_sequences: Optional[List[ReferenceSequence]] = None,
    ) -> List[HomoplasyEvent]:
        g_names = [g.name for g in genomes]
        by_mg: Dict[Tuple[str, str], List[AmpliconHit]] = defaultdict(list)
        for h in hits:
            if h.tier == "Strict":
                by_mg[(h.marker_id, h.genome_name)].append(h)

        refs_by_marker: Dict[str, List[ReferenceSequence]] = defaultdict(list)
        if ref_sequences:
            for r in ref_sequences:
                if r.marker_id:
                    refs_by_marker[r.marker_id].append(r)

        events: List[HomoplasyEvent] = []
        prio_map = {
            "TRUE_Type1_SSR_Flank_Indel_Comp": 5,
            "TRUE_Type1_Dual_SSR_Indel_Comp": 4,
            "TRUE_Type1_Flank_Flank_Indel_Comp": 3,
            "Type2_Compound_Motif_Shift": 2,
            "Type3_IntraRepeat_SNP": 1,
            "Type3_Flanking_SNP": 0,
        }

        for m in markers:
            mid = m.marker_id
            counts = [len(by_mg[(mid, gn)]) for gn in g_names]
            n_amp = sum(1 for c in counts if c >= 1)
            max_cp = max(counts) if counts else 0
            is_single = (max_cp == 1)

            by_len: Dict[int, List[Tuple[str, str]]] = defaultdict(list)
            for gn in g_names:
                gh = by_mg[(mid, gn)]
                if len(gh) == 1:
                    by_len[gh[0].amplicon_bp].append((f"{gn}_{gh[0].amplicon_bp}bp", gh[0].sequence))

            # Include any external reference sequences matching this marker_id and peak length
            for r in refs_by_marker.get(mid, []):
                by_len[len(r.sequence)].append((f"{r.seq_id}_{len(r.sequence)}bp", r.sequence))

            hom_peaks = [(L, seqs) for L, seqs in by_len.items() if len({s for _, s in seqs}) >= 2]
            if not hom_peaks:
                continue

            hom_peaks.sort(key=lambda x: (-len(x[1]), -len({s for _, s in x[1]})))
            best_pack = None

            for peak_bp, named_seqs in hom_peaks:
                aln = SequenceUtils.align_sequences(sorted(named_seqs), self.mafft_bin)
                by_sq: Dict[str, List[str]] = defaultdict(list)
                for nm, sq in aln:
                    by_sq[sq].append(nm)
                haps = sorted(by_sq.items(), key=lambda kv: (-len(kv[1]), kv[0]))

                for i in range(len(haps)):
                    for j in range(i + 1, len(haps)):
                        res = self.classify_pair(
                            haps[i][0], haps[j][0],
                            lf=len(m.f_primer), lr=len(m.r_primer),
                        )
                        pr = prio_map[res["category"]]
                        score = (pr, res["delta_bp"], min(len(haps[i][1]), len(haps[j][1])))
                        if best_pack is None or score > best_pack[0]:
                            best_pack = (score, peak_bp, named_seqs, aln, haps[i], haps[j], res)

            if best_pack is not None:
                _, peak_bp, named_seqs, aln, h1_pack, h2_pack, res = best_pack
                events.append(
                    HomoplasyEvent(
                        marker_id=mid,
                        reference=m.reference,
                        single_locus=is_single,
                        max_copies_strict=max_cp,
                        amplified_genomes=n_amp,
                        peak_bp=peak_bp,
                        equal_len_samples=len(named_seqs),
                        category=res["category"],
                        delta_bp=res["delta_bp"],
                        ssr_motif=res["ssr_motif"],
                        h1_reps=res["h1_reps"],
                        h2_reps=res["h2_reps"],
                        ssr_gap_block=res["ssr_gap_block"],
                        flank_gap_block=res["flank_gap_block"],
                        dist_between_bp=res["dist_between_bp"],
                        n_snps=res["n_snps"],
                        h1_n=len(h1_pack[1]),
                        h2_n=len(h2_pack[1]),
                        h1_samples=", ".join(sorted(h1_pack[1])),
                        h2_samples=", ".join(sorted(h2_pack[1])),
                        aligned_records=aln,
                        ssr_gap_span=res["ssr_gap_span"],
                        flank_gap_span=res["flank_gap_span"],
                    )
                )
        return events

    def analyze_raw_fasta_sequences(
        self,
        dataset_name: str,
        ref_sequences: List[ReferenceSequence],
    ) -> List[HomoplasyEvent]:
        """
        [EN] Direct FASTA mode: analyzes any user-supplied N sequences grouped by equal length.
        [RU] Прямой FASTA-режим: анализирует любые N последовательностей пользователя по равной длине.
        """
        by_len: Dict[int, List[Tuple[str, str]]] = defaultdict(list)
        for r in ref_sequences:
            by_len[len(r.sequence)].append((r.seq_id, r.sequence))

        events: List[HomoplasyEvent] = []
        for peak_bp, named_seqs in sorted(by_len.items(), key=lambda x: -len(x[1])):
            if len({s for _, s in named_seqs}) < 2:
                continue
            aln = SequenceUtils.align_sequences(named_seqs, self.mafft_bin)
            by_sq: Dict[str, List[str]] = defaultdict(list)
            for nm, sq in aln:
                by_sq[sq].append(nm)
            haps = sorted(by_sq.items(), key=lambda kv: (-len(kv[1]), kv[0]))
            res = self.classify_pair(haps[0][0], haps[1][0], lf=0, lr=0)
            events.append(
                HomoplasyEvent(
                    marker_id=f"{dataset_name}_{peak_bp}bp",
                    reference="Custom_FASTA",
                    single_locus=True,
                    max_copies_strict=1,
                    amplified_genomes=len(named_seqs),
                    peak_bp=peak_bp,
                    equal_len_samples=len(named_seqs),
                    category=res["category"],
                    delta_bp=res["delta_bp"],
                    ssr_motif=res["ssr_motif"],
                    h1_reps=res["h1_reps"],
                    h2_reps=res["h2_reps"],
                    ssr_gap_block=res["ssr_gap_block"],
                    flank_gap_block=res["flank_gap_block"],
                    dist_between_bp=res["dist_between_bp"],
                    n_snps=res["n_snps"],
                    h1_n=len(haps[0][1]),
                    h2_n=len(haps[1][1]),
                    h1_samples=", ".join(sorted(haps[0][1])),
                    h2_samples=", ".join(sorted(haps[1][1])),
                    aligned_records=aln,
                    ssr_gap_span=res["ssr_gap_span"],
                    flank_gap_span=res["flank_gap_span"],
                )
            )
        return events


# ==============================================================================
# 7. PUBLICATION FIGURE RENDERER (v4style) / ГЕНЕРАТОР ПУБЛИКАЦИОННЫХ РИСУНКОВ
# ==============================================================================
class V4StyleFigureRenderer:
    """
    [EN] Renders unified v4style figures (300 DPI PNG + vector PDF):
           - Native MAFFT base palette (A=#F8CBA6, T=#A7E6B7, G=#F28B82, C=#93C5FD);
           - SNP substitutions: native base color + red border (#DC2626) + UPPERCASE non-bold letter;
           - Deletions ('-'): soft pink cell (#FEE2E2) + red border (#DC2626).
    [RU] Строит единые публикационные рисунки в стиле v4style (300 DPI PNG + PDF):
           - Нативная палитра MAFFT (A=#F8CBA6, T=#A7E6B7, G=#F28B82, C=#93C5FD);
           - Замены SNP: цвет основания сохранён + красная рамка (#DC2626) + ЗАГЛАВНАЯ нежирная буква;
           - Делеции ('-'): розовая ячейка (#FEE2E2) + красная рамка (#DC2626).
    """
    C_INK        = "#0F172A"
    C_SUB        = "#475569"
    C_FLANK      = "#E2E8F0"
    C_BORDER     = "#0F172A"
    C_PRIMER_F   = "#1D4ED8"
    C_PRIMER_R   = "#1E3A8A"
    C_SSR_RED    = "#DC2626"
    C_SSR_AMBER  = "#D97706"
    C_LEN_GREEN  = "#047857"
    C_GUIDE_LINE = "#F59E0B"
    C_GUIDE_TXT  = "#B45309"
    C_HOM_BRACK  = "#DC2626"
    C_GRP_RED    = "#991B1B"
    C_GRP_AMBER  = "#92400E"
    C_GRP_SLATE  = "#334155"
    STD_BG       = {"A": "#F8CBA6", "T": "#A7E6B7", "G": "#F28B82", "C": "#93C5FD"}
    C_GAP_BG     = "#FEE2E2"
    C_RED_BOX    = "#DC2626"
    C_GAP_TXT    = "#B91C1C"

    def __init__(self, config: AuditConfig):
        self.cfg = config

    def render_event(self, ev: HomoplasyEvent, out_base: str) -> None:
        if not ev.aligned_records:
            return
        plt.rcParams["font.family"] = "sans-serif"
        plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
        plt.rcParams["pdf.fonttype"] = 42
        plt.rcParams["ps.fonttype"] = 42

        by_sq: Dict[str, List[str]] = defaultdict(list)
        for nm, sq in ev.aligned_records:
            by_sq[sq].append(nm)
        haps = sorted(by_sq.items(), key=lambda kv: (-len(kv[1]), kv[0]))
        h1_sq, h1_nms = haps[0]
        h2_sq, h2_nms = haps[1]

        L_aln = len(h1_sq)
        var_cols = [c for c in range(L_aln) if len({sq[c] for _, sq in ev.aligned_records}) > 1]
        if not var_cols:
            return

        ws = max(0, min(var_cols) - 8)
        we = min(L_aln, max(var_cols) + 8)
        if (we - ws) > 84:
            if ev.ssr_gap_span and ev.flank_gap_span:
                ws = max(0, min(ev.ssr_gap_span[0], ev.flank_gap_span[0]) - 6)
                we = min(L_aln, max(ev.ssr_gap_span[1], ev.flank_gap_span[1]) + 6)
            elif ev.ssr_gap_span:
                ws = max(0, ev.ssr_gap_span[0] - 8)
                we = min(L_aln, ev.ssr_gap_span[1] + 8)

        n_cols = we - ws
        ordered: List[Tuple[str, str, str]] = []
        spans: List[Tuple[int, int, int, str, int]] = []
        cur = 0
        g_cols = [self.C_GRP_RED, self.C_GRP_AMBER, self.C_GRP_SLATE]
        for hi, (sq, nms) in enumerate(haps):
            col = g_cols[min(hi, len(g_cols) - 1)]
            for nm in sorted(nms):
                ordered.append((nm, sq[ws:we], col))
            spans.append((cur, cur + len(nms) - 1, len(nms), col, hi))
            cur += len(nms)

        cons_win_chars = []
        for c in range(n_cols):
            ch_list = [sq[c] for _, sq, _ in ordered if sq[c] != "-"]
            cons_win_chars.append(Counter(ch_list).most_common(1)[0][0] if ch_list else "-")
        cons_win = "".join(cons_win_chars)

        n_seq = len(ordered)
        n_rows = n_seq + 1
        panel_a_in = 3.25
        panel_b_in = 1.35 + n_rows * 0.285
        title_in = 0.44 if self.cfg.show_figure_title else 0.06
        gap_in = 0.56
        bottom_in = 0.44
        fig_h = title_in + panel_a_in + gap_in + panel_b_in + bottom_in
        fig_w = 16.4

        fig = plt.figure(figsize=(fig_w, fig_h), dpi=self.cfg.figure_dpi)
        fig.patch.set_facecolor("white")

        gs = GridSpec(
            2, 1,
            height_ratios=[panel_a_in, panel_b_in],
            hspace=gap_in / (0.5 * (panel_a_in + panel_b_in)),
            left=0.020, right=0.985, top=1.0 - (title_in + 0.14) / fig_h, bottom=bottom_in / fig_h,
        )
        ax_top = fig.add_subplot(gs[0])
        ax_bot = fig.add_subplot(gs[1])

        if self.cfg.show_figure_title:
            fig.text(
                0.50, 1.0 - 0.24 / fig_h,
                f"{ev.marker_id} ({ev.peak_bp} bp; {ev.reference}) — {ev.category}",
                fontsize=12.4, fontweight="bold", color=self.C_INK, ha="center", va="center",
            )

        # --- PANEL A ---
        bar_h, h2 = 0.48, 0.24
        y1, y2 = 2.20, 1.02
        ax_top.set_xlim(-47.0, 134.5)
        ax_top.set_ylim(0.05, 3.20)
        ax_top.axis("off")

        a_pos = ax_top.get_position()
        fig.text(
            0.020, a_pos.y1 + 0.05 / fig_h,
            f"A) Amplicon structural organization of {ev.marker_id} (identical {ev.peak_bp} bp peak; {ev.category})",
            fontsize=10.4, fontweight="bold", color=self.C_INK, ha="left", va="bottom",
        )

        def short_list(nms: List[str]) -> str:
            cl = [re.sub(r"_\d+bp$", "", x) for x in sorted(nms)]
            return ", ".join(cl) if len(cl) <= 3 else ", ".join(cl[:3]) + f" (+{len(cl) - 3})"

        ssr_x = np.clip((ev.ssr_gap_span[0] / max(L_aln, 1)) * 100.0, 15.0, 76.0) if ev.ssr_gap_span else 55.0
        w1 = 12.0
        w2 = 8.0 if ev.delta_bp > 0 else 12.0

        f_w, r_w = 10.5, 10.5
        tracks_a = [
            (y1, f"H1: {short_list(h1_nms)}", f"Equal-length allele ({ev.peak_bp} bp; n = {len(h1_nms)})", w1, self.C_SSR_RED, ev.ssr_motif),
            (y2, f"H2: {short_list(h2_nms)}", f"Equal-length allele ({ev.peak_bp} bp; n = {len(h2_nms)})", w2, self.C_SSR_AMBER, f"Δ = ±{ev.delta_bp} bp" if ev.delta_bp else f"{ev.n_snps} SNP(s)"),
        ]
        for yc, tl, sl, sw, scol, slbl in tracks_a:
            y0 = yc - h2
            ax_top.text(-1.8, yc + 0.13, tl, fontsize=8.8, fontweight="bold", color=self.C_INK, ha="right", va="center")
            ax_top.text(-1.8, yc - 0.17, sl, fontsize=7.6, color=self.C_SUB, ha="right", va="center")
            ax_top.add_patch(patches.Rectangle((0.0, y0), 100.0, bar_h, facecolor=self.C_FLANK, edgecolor=self.C_BORDER, lw=1.0, zorder=2))
            ax_top.add_patch(patches.Rectangle((0.0, y0), f_w, bar_h, facecolor=self.C_PRIMER_F, edgecolor=self.C_BORDER, lw=1.0, zorder=3))
            ax_top.text(f_w * 0.5, yc, "F", fontsize=8.6, fontweight="bold", color="white", ha="center", va="center", zorder=4)
            ax_top.add_patch(patches.Rectangle((100.0 - r_w, y0), r_w, bar_h, facecolor=self.C_PRIMER_R, edgecolor=self.C_BORDER, lw=1.0, zorder=3))
            ax_top.text(100.0 - r_w * 0.5, yc, "R", fontsize=8.6, fontweight="bold", color="white", ha="center", va="center", zorder=4)
            ax_top.add_patch(patches.Rectangle((ssr_x, y0 - 0.02), sw, bar_h + 0.04, facecolor=scol, edgecolor=self.C_BORDER, lw=1.0, zorder=4))
            ax_top.text(
                ssr_x + sw * 0.5, y0 + bar_h + 0.10, slbl, fontsize=8.1, fontweight="bold", color=scol,
                ha="center", va="bottom", bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.90), zorder=8,
            )
            ax_top.text(102.0, yc, f"Σ = {ev.peak_bp} bp", fontsize=9.0, fontweight="bold", color=self.C_LEN_GREEN, ha="left", va="center")

        ax_top.plot([ssr_x + w2 * 0.5, ssr_x + w2 * 0.5], [y2 - h2 - 0.18, y1 + h2 + 0.14], color=self.C_GUIDE_LINE, ls="--", lw=1.4, zorder=5)
        ax_top.text(
            ssr_x + w2 * 0.5, y2 - h2 - 0.30,
            f"Cryptic polymorphism at equal {ev.peak_bp} bp length (zoomed in Panel B)",
            fontsize=8.2, fontweight="bold", color=self.C_GUIDE_TXT, ha="center", va="top",
        )

        bx_r = 117.0
        ax_top.plot([bx_r - 1.4, bx_r, bx_r, bx_r - 1.4], [y1, y1, y2, y2], color=self.C_HOM_BRACK, lw=1.6, zorder=6)
        ax_top.text(bx_r + 1.6, 0.5 * (y1 + y2), f"Size Homoplasy\n(1 peak, {ev.peak_bp} bp)",
                    fontsize=8.4, fontweight="bold", color=self.C_HOM_BRACK, ha="left", va="center")

        # --- PANEL B ---
        left_margin = max(14.0, n_cols * 0.25)
        right_margin = max(12.0, n_cols * 0.23)
        ax_bot.set_xlim(-left_margin, n_cols + right_margin)
        ax_bot.set_ylim(-1.15, n_rows + 1.05)
        ax_bot.axis("off")

        b_pos = ax_bot.get_position()
        fig.text(
            0.020, b_pos.y1 + 0.04 / fig_h,
            f"B) Multiple sequence alignment of equal-length {ev.peak_bp} bp alleles across {n_seq} samples (positions {ws+1}–{we} of {L_aln} bp)",
            fontsize=10.4, fontweight="bold", color=self.C_INK, ha="left", va="bottom",
        )

        start_pos = ws + 1
        shown_ticks = {start_pos, start_pos + n_cols - 1} | {p for p in range(start_pos, start_pos + n_cols) if p % 10 == 0}
        for j in range(n_cols):
            pos = start_pos + j
            if pos in shown_ticks:
                ax_bot.text(j + 0.5, n_rows + 0.14, str(pos), fontsize=7.6, fontweight="bold", color=self.C_SUB, ha="center", va="bottom")

        nuc_fs = 7.2 if n_cols >= 72 else (7.6 if n_cols >= 62 else 8.2)
        y_cons = n_rows - 1
        ax_bot.text(-0.6, y_cons + 0.5, "Consensus", fontsize=8.2, fontweight="bold", color=self.C_INK, ha="right", va="center")
        for j, ch in enumerate(cons_win):
            ax_bot.add_patch(patches.Rectangle((j, y_cons + 0.05), 1.0, 0.90,
                                               facecolor=self.STD_BG.get(ch, "#E2E8F0"), edgecolor="#64748B", linewidth=0.5, zorder=2))
            ax_bot.text(j + 0.5, y_cons + 0.5, ch.lower(), fontfamily="monospace", fontsize=nuc_fs, fontweight="bold", color=self.C_INK, ha="center", va="center", zorder=7)
        ax_bot.plot([-left_margin + 0.4, n_cols + 0.2], [y_cons - 0.02, y_cons - 0.02], color=self.C_INK, lw=1.2, zorder=8)

        for idx, (nm, sq, nm_col) in enumerate(ordered):
            y = (n_rows - 2) - idx
            ax_bot.text(-0.6, y + 0.5, nm, fontsize=8.0, fontweight="bold", color=nm_col, ha="right", va="center")
            for j, ch in enumerate(sq):
                is_gap = (ch == "-")
                is_diff = (not is_gap) and (ch != cons_win[j])
                if is_gap:
                    ax_bot.add_patch(patches.Rectangle((j, y + 0.05), 1.0, 0.90, facecolor=self.C_GAP_BG, edgecolor=self.C_RED_BOX, linewidth=1.3, zorder=4))
                    disp, tc, fw = "-", self.C_GAP_TXT, "bold"
                elif is_diff:
                    ax_bot.add_patch(patches.Rectangle((j, y + 0.05), 1.0, 0.90, facecolor=self.STD_BG.get(ch, "#F1F5F9"), edgecolor=self.C_RED_BOX, linewidth=1.3, zorder=5))
                    disp, tc, fw = ch.upper(), self.C_INK, "normal"
                else:
                    ax_bot.add_patch(patches.Rectangle((j, y + 0.05), 1.0, 0.90, facecolor=self.STD_BG.get(ch, "#F1F5F9"), edgecolor="#FFFFFF", linewidth=0.35, zorder=2))
                    disp, tc, fw = ch.lower(), self.C_INK, "normal"
                ax_bot.text(j + 0.5, y + 0.5, disp, fontfamily="monospace", fontsize=nuc_fs, fontweight=fw, color=tc, ha="center", va="center", zorder=7)

        for j in range(n_cols):
            col_chars = [sq[j] for _, sq, _ in ordered]
            if "-" in col_chars:
                sym, scol = "-", self.C_RED_BOX
            elif len(set(col_chars)) == 1:
                sym, scol = "*", "#94A3B8"
            else:
                sym, scol = "×", "#D97706"
            ax_bot.text(j + 0.5, -0.45, sym, fontfamily="monospace", fontsize=8.2, fontweight="bold", color=scol, ha="center", va="center")

        bx = n_cols + n_cols * 0.012
        bw_tick = n_cols * 0.012
        for r_top, r_bot, cnt, gcol, hi in spans:
            yt = (n_rows - 2 - r_top) + 0.86
            yb = (n_rows - 2 - r_bot) + 0.14
            ax_bot.plot([bx, bx + bw_tick, bx + bw_tick, bx], [yt, yt, yb, yb], color=gcol, lw=1.6, zorder=6)
            ax_bot.text(bx + bw_tick + n_cols * 0.008, 0.5 * (yt + yb), f"{ev.peak_bp} bp (n = {cnt})\nHaplotype H{hi+1}",
                        fontsize=8.0, fontweight="bold", color=gcol, ha="left", va="center")

        fig.text(
            0.020, 0.18 / fig_h,
            "MAFFT alignment colors: orange — A, green — T, red — G, blue — C; "
            "red border with uppercase letter — SNP substitution (native base color preserved); pink cell with red border — deletion ('-')",
            fontsize=7.9, color=self.C_SUB, ha="left", va="center",
        )

        fig.savefig(out_base + ".pdf", format="pdf", facecolor="white", bbox_inches="tight", pad_inches=0.14)
        fig.savefig(out_base + ".png", dpi=self.cfg.figure_dpi, facecolor="white", bbox_inches="tight", pad_inches=0.14)
        plt.close(fig)


# ==============================================================================
# 8. MAIN FACADE / ГЛАВНЫЙ КЛАСС-ОРКЕСТРАТОР ПАЙПЛАЙНА
# ==============================================================================
class MultigenomeSSRAuditor:
    """
    [EN] High-level facade class orchestrating the complete multigenome SSR &
         size homoplasy audit pipeline for any N markers and M genome assemblies.
    [RU] Главный класс-фасад, объединяющий весь пайплайн мультигеномного аудита SSR
         и размерной гомоплазии для произвольных N маркеров и M геномных сборок.
    """
    def __init__(self, config: Optional[AuditConfig] = None):
        self.cfg = config or AuditConfig()
        self.scanner = InSilicoPCRScanner(self.cfg)
        self.classifier = HomoplasyClassifier(self.cfg)
        self.renderer = V4StyleFigureRenderer(self.cfg)

    def _msg(self, en: str, ru: str) -> str:
        if self.cfg.lang == "en":
            return en
        if self.cfg.lang == "ru":
            return ru
        return f"{en} / {ru}"

    def run(
        self,
        out_dir: str,
        markers: Optional[List[MarkerSpec]] = None,
        markers_file: Optional[str] = None,
        marker_ids: Optional[Sequence[str]] = None,
        genomes: Optional[List[GenomeAssembly]] = None,
        genomes_dir: Optional[str] = None,
        genome_files: Optional[Sequence[str]] = None,
        genome_manifest: Optional[str] = None,
        max_genomes: Optional[int] = None,
        reference_fasta_files: Optional[Sequence[str]] = None,
        alias_rules: Optional[List[Tuple[str, str]]] = None,
    ) -> Dict[str, Any]:
        """
        [EN] Executes the full audit workflow and exports Excel, FASTA, and PDF/PNG figures.
        [RU] Выполняет полный цикл аудита и сохраняет Excel-отчёт, FASTA и рисунки PDF/PNG.
        """
        os.makedirs(out_dir, exist_ok=True)
        fasta_dir = os.path.join(out_dir, "MAFFT_Alignments")
        fig_dir = os.path.join(out_dir, "Homoplasy_Figures_v4style")
        os.makedirs(fasta_dir, exist_ok=True)
        os.makedirs(fig_dir, exist_ok=True)

        # 1. Load markers / Загрузка маркеров
        if markers is None and markers_file is not None:
            markers = InputLoader.load_markers(markers_file, marker_ids=marker_ids, min_seed_len=self.cfg.seed_len)
        elif markers is not None and marker_ids is not None:
            markers = InputLoader.load_markers(markers, marker_ids=marker_ids, min_seed_len=self.cfg.seed_len)

        # 2. Load genomes / Загрузка геномных сборок
        if genomes is None:
            genomes = InputLoader.load_genomes(
                genomes_dir=genomes_dir,
                genome_files=genome_files,
                genome_manifest=genome_manifest,
                alias_rules=alias_rules,
                min_size_bytes=self.cfg.min_genome_file_bytes,
                max_genomes=max_genomes,
            )

        # 3. Load optional reference sequences / Загрузка опциональных референсных сиквенсов
        ref_seqs: List[ReferenceSequence] = []
        if reference_fasta_files:
            default_mid = markers[0].marker_id if (markers and len(markers) == 1) else None
            ref_seqs = InputLoader.load_reference_sequences(reference_fasta_files, default_marker_id=default_mid)

        # Mode A: Direct FASTA sequence comparison (when no primer table is provided)
        if not markers and ref_seqs:
            print(self._msg(
                f"[FASTA MODE] Analyzing {len(ref_seqs)} input sequences directly...",
                f"[РЕЖИМ FASTA] Прямой анализ {len(ref_seqs)} входных последовательностей...",
            ))
            events = self.classifier.analyze_raw_fasta_sequences("Custom_FASTA", ref_seqs)
            df_hom = pd.DataFrame([ {k: v for k, v in e.__dict__.items() if not k.endswith(("_records", "_span"))} for e in events ])
            xlsx_path = os.path.join(out_dir, "Homoplasy_Audit_Report.xlsx")
            df_hom.to_excel(xlsx_path, index=False)
            for idx, ev in enumerate(events[: self.cfg.top_n_figures_per_type], 1):
                safe = re.sub(r"[^A-Za-z0-9_.\-]+", "_", ev.marker_id)
                fa_out = os.path.join(fasta_dir, f"{safe}_mafft.fasta")
                with open(fa_out, "w", encoding="utf-8") as fh:
                    for nm, sq in ev.aligned_records:
                        fh.write(f">{nm}\n{sq}\n")
                if self.cfg.render_figures:
                    self.renderer.render_event(ev, os.path.join(fig_dir, f"Fig_{idx}_{safe}_v4style"))
            return {"homoplasy_df": df_hom, "events": events, "report_path": xlsx_path}

        if not markers or not genomes:
            raise ValueError(self._msg(
                "Both markers (primers) and genome assemblies must be provided!",
                "Необходимо указать и маркеры (праймеры), и полногеномные сборки!",
            ))

        print("=" * 96)
        print(self._msg(
            f"MULTIGENOME SSR & HOMOPLASY AUDIT | Markers: {len(markers)} | Genomes: {len(genomes)}",
            f"МУЛЬТИГЕНОМНЫЙ АУДИТ SSR И ГОМОПЛАЗИИ | Маркеров: {len(markers)} | Геномов: {len(genomes)}",
        ))
        print("=" * 96)

        # 4. In silico PCR scan / Сканирование in silico ПЦР
        cache_path = os.path.join(out_dir, "Amplicons_Cache.json.gz")
        hits = self.scanner.scan(markers, genomes, cache_path=cache_path)

        # 5. Population & discrimination metrics / Популяционные метрики
        df_metrics = PopulationMetricsCalculator.compute_marker_table(markers, genomes, hits)

        # 6. Homoplasy classification / Классификация гомоплазии
        events = self.classifier.analyze_markers(markers, genomes, hits, ref_sequences=ref_seqs)
        df_hom = pd.DataFrame([
            {k: v for k, v in e.__dict__.items() if not k.endswith(("_records", "_span"))}
            for e in events
        ])
        df_hits = pd.DataFrame([
            {k: v for k, v in h.__dict__.items() if k != "sequence"}
            for h in hits
        ])

        # 7. Export Excel report / Экспорт сводки в Excel
        xlsx_path = os.path.join(out_dir, "Multigenome_SSR_Homoplasy_Report.xlsx")
        with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
            df_metrics.to_excel(writer, sheet_name="Marker_Metrics_Summary", index=False)
            if not df_hom.empty:
                df_hom.to_excel(writer, sheet_name="Homoplasy_Events", index=False)
                cat_sum = df_hom.groupby(["single_locus", "category"]).size().reset_index(name="Count")
                cat_sum.to_excel(writer, sheet_name="Homoplasy_Counts", index=False)
            if not df_hits.empty:
                df_hits.to_excel(writer, sheet_name="All_Chromosomal_Hits", index=False)

        # 8. Export MAFFT FASTAs & v4style figures / Экспорт выравниваний и рисунков
        type_counters: Dict[str, int] = Counter()
        for ev in events:
            safe_id = re.sub(r"[^A-Za-z0-9_.\-]+", "_", ev.marker_id)
            fa_out = os.path.join(fasta_dir, f"{safe_id}_{ev.peak_bp}bp_aligned.fasta")
            with open(fa_out, "w", encoding="utf-8") as fh:
                for nm, sq in ev.aligned_records:
                    fh.write(f">{nm}\n{sq}\n")

            if self.cfg.render_figures and ev.single_locus:
                short_cat = ev.category.split("_")[0] + "_" + ev.category.split("_")[1]
                if type_counters[short_cat] < self.cfg.top_n_figures_per_type:
                    type_counters[short_cat] += 1
                    fig_base = os.path.join(fig_dir, f"{short_cat}_{type_counters[short_cat]}_{safe_id}_{ev.peak_bp}bp_v4style")
                    self.renderer.render_event(ev, fig_base)

        print("-" * 96)
        print(self._msg(
            f"[DONE] Report saved: {xlsx_path} | Homoplasy events detected: {len(events)}",
            f"[ГОТОВО] Отчёт сохранён: {xlsx_path} | Выявлено случаев гомоплазии: {len(events)}",
        ))
        return {
            "metrics_df": df_metrics,
            "homoplasy_df": df_hom,
            "hits_df": df_hits,
            "events": events,
            "report_path": xlsx_path,
        }


# ==============================================================================
# 9. COMMAND-LINE INTERFACE (CLI) / ИНТЕРФЕЙС КОМАНДНОЙ СТРОКИ
# ==============================================================================
def build_cli_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "[EN] Scalable OOP Multigenome In Silico PCR & SSR Size Homoplasy Auditor.\n"
            "[RU] Масштабируемый ООП-аудитор in silico ПЦР и размерной гомоплазии SSR-маркеров."
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "-m", "--markers", type=str, default=None,
        help="[EN] Path to markers/primers table (.tsv, .csv, .xlsx)\n[RU] Путь к таблице маркеров/праймеров (.tsv, .csv, .xlsx)",
    )
    parser.add_argument(
        "--marker-ids", nargs="+", default=None,
        help="[EN] Optional subset of N marker IDs to analyze\n[RU] Опциональный список из N ID маркеров для выборочного анализа",
    )
    parser.add_argument(
        "-g", "--genomes-dir", type=str, default=None,
        help="[EN] Directory containing whole-genome FASTA assemblies (.fna/.fa/.fasta[.gz])\n[RU] Папка с полногеномными сборками (.fna/.fa/.fasta[.gz])",
    )
    parser.add_argument(
        "--genome-files", nargs="+", default=None,
        help="[EN] Explicit list of N genome FASTA files\n[RU] Явный список из N FASTA-файлов геномов",
    )
    parser.add_argument(
        "--genome-manifest", type=str, default=None,
        help="[EN] Manifest table (TSV/CSV/XLSX) with Name and Path columns\n[RU] Таблица-манифест (TSV/CSV/XLSX) с колонками Name и Path",
    )
    parser.add_argument(
        "--max-genomes", type=int, default=None,
        help="[EN] Limit analysis to the first N genomes\n[RU] Ограничить анализ первыми N геномами",
    )
    parser.add_argument(
        "-r", "--ref-fasta", nargs="+", default=None,
        help="[EN] Optional reference/clone/amplicon FASTA file(s) to include\n[RU] Опциональные FASTA-файлы референсных/клоновых последовательностей",
    )
    parser.add_argument(
        "-o", "--out-dir", type=str, default="SSR_Multigenome_Audit_Output",
        help="[EN] Output directory (default: SSR_Multigenome_Audit_Output)\n[RU] Папка результатов (по умолчанию: SSR_Multigenome_Audit_Output)",
    )
    parser.add_argument(
        "--seed-len", type=int, default=10,
        help="[EN] Exact 3'-seed length in bp (default: 10)\n[RU] Длина точного 3'-сида в п.н. (по умолчанию: 10)",
    )
    parser.add_argument(
        "--max-mm", type=int, default=1,
        help="[EN] Max 5'-region primer mismatches (default: 1)\n[RU] Макс. несовпадений в 5'-области праймера (по умолчанию: 1)",
    )
    parser.add_argument(
        "--workers", type=int, default=None,
        help="[EN] Number of parallel CPU worker processes\n[RU] Число параллельных процессов CPU",
    )
    parser.add_argument(
        "--no-cache", action="store_true",
        help="[EN] Disable amplicon JSON cache\n[RU] Отключить кеширование ампликонов",
    )
    parser.add_argument(
        "--no-figures", action="store_true",
        help="[EN] Skip PNG/PDF figure rendering\n[RU] Не строить графики PNG/PDF",
    )
    parser.add_argument(
        "--show-title", action="store_true",
        help="[EN] Show top title on figures (default: hidden for MDPI)\n[RU] Показывать верхний заголовок на рисунках",
    )
    parser.add_argument(
        "--lang", choices=["en", "ru", "bilingual"], default="bilingual",
        help="[EN] Console message language (en / ru / bilingual)\n[RU] Язык сообщений в консоли (en / ru / bilingual)",
    )
    return parser


def main() -> None:
    parser = build_cli_parser()
    args = parser.parse_args()

    cfg = AuditConfig(
        seed_len=args.seed_len,
        max_mm_5prime=args.max_mm,
        max_workers=args.workers,
        use_cache=not args.no_cache,
        render_figures=not args.no_figures,
        show_figure_title=args.show_title,
        lang=args.lang,
    )
    auditor = MultigenomeSSRAuditor(cfg)
    auditor.run(
        out_dir=args.out_dir,
        markers_file=args.markers,
        marker_ids=args.marker_ids,
        genomes_dir=args.genomes_dir,
        genome_files=args.genome_files,
        genome_manifest=args.genome_manifest,
        max_genomes=args.max_genomes,
        reference_fasta_files=args.ref_fasta,
    )


if __name__ == "__main__":
    main()
