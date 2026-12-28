"""
Run the joint (multi-tissue) analysis of many genes in parallel.

One process reads the SNP covariance file and cuts it into blocks of whole genes.
Worker processes parse the blocks and run the same per-gene code as the serial version.
Results are returned in file order, so the output matches the serial run.
Workers are forked, so they share the loaded models and GWAS data instead of loading them again.
"""
import copy
import gc
import gzip
import logging
import multiprocessing
import traceback
from collections import deque
from concurrent.futures import ProcessPoolExecutor

from . import JointAnalysis
from .. import Exceptions
from ..misc import DataFrameStreamer

BLOCK_SIZE = 16 * 1024 * 1024
_context = None  # Set before forking; inherited by the workers


def gene_blocks(file, block_size=BLOCK_SIZE):
    """Yield blocks of whole lines (bytes). Rows of one gene are never split across blocks.
    `file` is a binary file, past its header, with the gene in the first column."""
    buffer = b""
    while True:
        data = file.read(block_size)
        if not data:
            break
        buffer += data
        end = buffer.rfind(b"\n")
        if end < 0:
            continue
        # The last complete line's gene may continue in the next read: hold that gene back
        last = buffer[buffer.rfind(b"\n", 0, end) + 1:end].split(None, 1)
        if not last:
            continue
        gene = last[0]
        if buffer.startswith(gene) and buffer[len(gene):len(gene) + 1].isspace():
            continue
        cut = min(x for x in (buffer.find(b"\n" + gene + s) for s in (b"\t", b" ")) if x >= 0) + 1
        yield buffer[:cut]
        buffer = buffer[cut:]
    if buffer.strip():
        yield buffer


def _process_block(block, header, throw):
    context = copy.copy(_context)
    context.snp_covariance_streamer = DataFrameStreamer.stream_lines(
        block.decode().splitlines(), header, "GENE", additional_skip_row_check=context.skip_row_check)
    results = []
    for gene in context.get_genes():
        try:
            results.append(JointAnalysis.joint_analysis(context, gene))
        except Exception:
            if throw:
                raise
            logging.info("Error in gene %s\n%s", gene, traceback.format_exc())
    return results


def joint_analysis(context, workers, throw=False, max_genes=None, report=None):
    global _context
    if getattr(context, "snp_covariance_path", None) is None:
        raise Exceptions.InvalidArguments("--workers needs --snp_covariance")
    if "fork" not in multiprocessing.get_all_start_methods():
        raise Exceptions.InvalidArguments("--workers is not supported on this operating system")

    path = context.snp_covariance_path
    results = []
    _context = context
    gc.collect()
    gc.freeze()  # Keeps garbage collection from copying the shared memory in each worker
    try:
        with (gzip.open if ".gz" in path else open)(path, "rb") as file, \
                ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
            header = file.readline().decode().split()
            if header[0] != "GENE":
                raise Exceptions.InvalidArguments("--workers needs GENE as the first column of the SNP covariance")
            pending = deque()  # Bounded, so that blocks don't pile up in memory

            def collect():
                results.extend(pending.popleft().result())
                if report:
                    report(len(results))

            try:
                for block in gene_blocks(file):
                    pending.append(pool.submit(_process_block, block, header, throw))
                    if len(pending) >= 4 * workers:
                        collect()
                    if max_genes and len(results) >= max_genes:
                        break
                while pending and not (max_genes and len(results) >= max_genes):
                    collect()
            finally:
                for p in pending:
                    p.cancel()
    finally:
        gc.unfreeze()
        _context = None
    return results[:max_genes] if max_genes else results
