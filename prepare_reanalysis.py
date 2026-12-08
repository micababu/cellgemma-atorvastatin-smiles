"""Restore the frozen study files and verify the small model assets for CPU analysis."""
import argparse
import hashlib
import json
import os
import shutil
import tempfile
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent
STUDY = ROOT / "atorvastatin"
SOURCES = ROOT / "CellGemma_results/sources"
REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"
MODEL = "google/cellgemma-e4b"
CHECKPOINT = "a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01"
SNAPSHOT = f"hub/models--google--cellgemma-e4b/snapshots/{REVISION}"
MODEL_FILES = ("config.json", "generation_config.json", "tokenizer.json",
               "tokenizer_config.json", "decoders/tahoe/model.safetensors")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def restore_checkpoint():
    archive = STUDY / "Atorvastatin_v3_37.zip"
    if digest(archive) != CHECKPOINT:
        raise ValueError(f"SHA-256 mismatch for {archive.name}")
    folder = (STUDY / "cloud").resolve()
    with zipfile.ZipFile(archive) as source:
        for item in source.infolist():
            path = (folder / item.filename).resolve()
            if not path.is_relative_to(folder):
                raise ValueError(f"Unexpected checkpoint path {item.filename}")
            if item.is_dir() or "__pycache__" in path.parts or path.suffix == ".pyc":
                continue
            path.parent.mkdir(parents=True, exist_ok=True)
            data = source.read(item)
            if not path.exists() or path.read_bytes() != data:
                path.write_bytes(data)
    print("Restored the original prompts, 37 run records, saved arrays, runner and tests.")


def prepare(snapshot=None, only_extract=False):
    restore_checkpoint()
    if only_extract:
        return
    records = {r["file"]: r for r in json.loads((SOURCES / "retrieval.json").read_bytes())}
    for name in MODEL_FILES:
        relative = f"{SNAPSHOT}/{name}"
        expected = records[relative]["sha256"]
        target = SOURCES / relative
        if target.is_file() and digest(target) == expected:
            continue
        if snapshot is None:
            from huggingface_hub import hf_hub_download
            source = Path(hf_hub_download(MODEL, filename=name, revision=REVISION))
        else:
            source = snapshot / name
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=target.parent) as temp:
            pending = Path(temp) / "asset"
            shutil.copyfile(source, pending)
            if digest(pending) != expected:
                raise ValueError(f"SHA-256 mismatch for {name}")
            os.replace(pending, target)
    print("Verified the pinned tokenizer, configuration and Tahoe expression decoder.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--snapshot", type=Path, help="Read the pinned model assets from an existing local snapshot.")
    group.add_argument("--only-extract", action="store_true", help="Unpack the raw checkpoint without fetching model assets.")
    args = parser.parse_args()
    prepare(args.snapshot, args.only_extract)
