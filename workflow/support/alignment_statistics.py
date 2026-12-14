"""Read and append family alignment statistics from live or archived outputs."""

import io
import os
import re
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy
import pandas
from parallel_io import bounded_results


def _alignment_stats_columns():
    return [
        "No_of_taxa",
        "Alignment_length",
        "Total_matrix_cells",
        "Undetermined_characters",
        "Missing_percent",
        "No_variable_sites",
        "Parsimony_informative_sites",
        "GC_content",
    ]


def _visible_entries(path):
    return [entry for entry in os.listdir(path) if not entry.startswith(".")]


def _read_alignment_stats_file(file_path, og_id, alignment_stats_cols):
    tmp = pandas.read_csv(file_path, sep="\t", header=0, usecols=alignment_stats_cols, nrows=1, low_memory=False)
    # usecols filters columns but retains their order in the input header.
    if tmp.columns.to_list() != alignment_stats_cols:
        tmp = tmp.loc[:, alignment_stats_cols]
    return og_id, tmp.iloc[0].to_list()


def _read_alignment_stats_store_file(store, subdir, file_name, og_id, alignment_stats_cols):
    with store.open_binary(subdir, file_name) as handle:
        return _read_alignment_stats_file(handle, og_id, alignment_stats_cols)


# Only group simple numeric records whose values keep their meaning when
# pandas infers types across rows. In particular, larger integers could lose
# precision in a column containing a missing value or a decimal.
_NUMERIC_CELL = re.compile(rb"(?:[0-9]{1,15}(?:\.[0-9]{1,24})?|NA|NaN|nan|)")


def _numeric_row(data, columns):
    if not data.isascii() or b'"' in data or b"\0" in data:
        return None
    lines = data.splitlines()
    if len(lines) != 2:
        return None
    header = lines[0].decode("ascii").split("\t")
    cells = lines[1].split(b"\t")
    if len(header) != len(cells) or len(set(header)) != len(header):
        return None
    fields = dict(zip(header, cells, strict=True))
    if not all(col in fields and _NUMERIC_CELL.fullmatch(fields[col]) for col in columns):
        return None
    return b"\t".join(fields[col] for col in columns)


def _read_summary_row(directory, store, subdir, name, og_id, columns):
    path = os.path.join(directory, name)
    if store is None and not name.endswith(".tsv"):
        return _read_alignment_stats_file(path, og_id, columns)
    source = open(path, "rb") if store is None else store.open_binary(subdir, name)
    with source as handle:
        if handle.seekable():
            data = handle.read(8193)
            if len(data) <= 8192:
                row = _numeric_row(data, columns)
                if row is not None:
                    return og_id, row
            handle.seek(0)
        # Preserve pandas' handling of quoted fields, extra rows, unusual
        # numeric formats, missing columns and invalid input.
        return _read_alignment_stats_file(handle, og_id, columns)


def _parse_summary_rows(rows):
    pending = []

    def flush():
        ids, lines = zip(*pending, strict=True)
        frame = pandas.read_csv(io.BytesIO(b"\n".join(lines)), sep="\t", header=None, low_memory=False)
        pending.clear()
        return zip(ids, frame.to_numpy().tolist(), strict=True)

    for og_id, values in rows:
        if isinstance(values, bytes):
            pending.append((og_id, values))
            if len(pending) == 256:
                yield from flush()
        else:
            yield og_id, values
    if pending:
        yield from flush()


def append_alignment_stats(df, dir_alignment_stats, extension, ncpu, extract_id, store=None, logical_subdir=None, *, columns_before_check=False):
    alignment_stats_cols = _alignment_stats_columns()
    alignment_stats_new_cols = [f"{col}_{extension}" for col in alignment_stats_cols]

    def initialize_columns():
        for column in alignment_stats_new_cols:
            df[column] = numpy.nan

    with store.read_batch() if store is not None else nullcontext():
        if store is None and not os.path.isdir(dir_alignment_stats):
            print(f"{extension}: {dir_alignment_stats} was not found. Skipping.", flush=True)
            result_rows = None
        elif store is not None and logical_subdir not in store.logical_subdirs():
            print(f"{extension}: logical subdirectory {logical_subdir} was not found. Skipping.", flush=True)
            result_rows = None
        else:
            result_rows = _summary_rows(df, dir_alignment_stats, ncpu, extract_id, store, logical_subdir, alignment_stats_cols)

    if columns_before_check or result_rows is not None:
        initialize_columns()
    if result_rows is None:
        return df, False
    if result_rows:
        result_df = pandas.DataFrame.from_records(
            [values for _, values in result_rows],
            index=[og_id for og_id, _ in result_rows],
            columns=alignment_stats_new_cols,
        )
        df.loc[result_df.index, alignment_stats_new_cols] = result_df

    print(f"{extension}: {len(result_rows)} alignment-statistics results were appended.", flush=True)
    return df, True


def _summary_rows(df, dir_alignment_stats, ncpu, extract_id, store, logical_subdir, alignment_stats_cols):
    files = sorted(_visible_entries(dir_alignment_stats)) if store is None else store.file_names(logical_subdir)
    queued = []
    seen_ogs = set()
    valid_ogs = set(df.index.astype(str))
    for file in files:
        file_path = os.path.join(dir_alignment_stats, file)
        if store is None and not os.path.isfile(file_path):
            continue
        og_id = extract_id(file)
        if og_id is None:
            continue
        if og_id in seen_ogs:
            continue
        if og_id not in valid_ogs:
            continue
        seen_ogs.add(og_id)
        queued.append((file, og_id))

    arguments = ((dir_alignment_stats, store, logical_subdir, file, og_id, alignment_stats_cols)
                 for file, og_id in queued)
    if ncpu > 1 and len(queued) > 1:
        max_workers = min(ncpu, len(queued))
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            rows = bounded_results(executor, _read_summary_row, arguments, max_workers * 8)
            return list(_parse_summary_rows(rows))
    return list(_parse_summary_rows(_read_summary_row(*args) for args in arguments))
