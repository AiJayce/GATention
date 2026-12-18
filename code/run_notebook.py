"""Execute a notebook cell by cell, writing the result back after every cell.

Why not ``jupyter nbconvert --execute``: it writes the file once, at the end. A
long run then shows nothing until it finishes, and a crash in the last cell
loses every output before it. This saves after each cell, so the notebook on
disk is always the state of the run and can be watched while it goes.

Outputs are replaced per cell, not cleared up front, so earlier figures stay
visible while later cells are still running.
"""

from __future__ import annotations

import argparse
import json
import os
import queue
import sys
import time
from pathlib import Path

import nbformat
from jupyter_client.manager import KernelManager


def _default_kernel() -> str:
    """Kernel name: $SCGAT_KERNEL, else local_paths.json next to this file, else python3."""
    local = Path(__file__).resolve().parent / "local_paths.json"
    if "SCGAT_KERNEL" in os.environ:
        return os.environ["SCGAT_KERNEL"]
    if local.exists():
        return json.loads(local.read_text()).get("kernel", "python3")
    return "python3"


def run(path: Path, kernel: str, start: int, stop: int | None, timeout: float) -> int:
    notebook = nbformat.read(path, as_version=4)
    manager = KernelManager(kernel_name=kernel)
    manager.start_kernel()
    client = manager.client()
    client.start_channels()
    client.wait_for_ready(timeout=120)
    failures = 0
    try:
        for position, cell in enumerate(notebook.cells):
            if cell.cell_type != "code" or position < start:
                continue
            if stop is not None and position > stop:
                break
            label = cell.source.strip().splitlines()[0][:70] if cell.source.strip() else "<empty>"
            print(f"[{position:3d}] {label}", flush=True)
            began = time.time()
            outputs, status = execute(client, cell.source, timeout)
            cell.outputs = outputs
            cell.execution_count = position + 1
            nbformat.write(notebook, path)
            print(f"      {status} in {time.time()-began:.0f}s", flush=True)
            if status == "error":
                failures += 1
                break
    finally:
        client.stop_channels()
        manager.shutdown_kernel()
    return failures


def execute(client, source: str, timeout: float) -> tuple[list, str]:
    """Send one cell and collect its outputs until the kernel reports idle."""
    message_id = client.execute(source)
    outputs, status = [], "ok"
    while True:
        try:
            message = client.get_iopub_msg(timeout=timeout)
        except queue.Empty:
            return outputs, "timeout"
        if message["parent_header"].get("msg_id") != message_id:
            continue
        kind, content = message["header"]["msg_type"], message["content"]
        if kind == "status" and content["execution_state"] == "idle":
            return outputs, status
        if kind == "stream":
            outputs.append(nbformat.v4.new_output("stream", name=content["name"], text=content["text"]))
            if content["name"] == "stdout":
                sys.stdout.write(content["text"])
                sys.stdout.flush()
        elif kind in ("display_data", "execute_result"):
            outputs.append(nbformat.v4.new_output(kind, data=content["data"], metadata=content["metadata"]))
        elif kind == "error":
            outputs.append(nbformat.v4.new_output("error", ename=content["ename"],
                                                  evalue=content["evalue"], traceback=content["traceback"]))
            print("\n".join(content["traceback"][-12:]), flush=True)
            status = "error"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebook", type=Path)
    parser.add_argument("--kernel", default=_default_kernel())
    parser.add_argument("--start", type=int, default=0, help="first cell position to run")
    parser.add_argument("--stop", type=int, default=None, help="last cell position to run")
    parser.add_argument("--timeout", type=float, default=7200)
    args = parser.parse_args()
    return 1 if run(args.notebook, args.kernel, args.start, args.stop, args.timeout) else 0


if __name__ == "__main__":
    raise SystemExit(main())
