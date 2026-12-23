
import json
import os
import re
import shutil
import sqlite3
import subprocess
import tempfile
import uuid
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel


APP_ROOT = Path(__file__).resolve().parent
DATABASE_PATH = Path(os.environ.get("CUTICULOME_DB_PATH", APP_ROOT / "data" / "cuticulome.db"))
CLASSIFIER_DIR = Path(
    os.environ.get("CUTICULOME_CLASSIFIER_DIR", APP_ROOT / "db_working_classifier")
)
CLASSIFIER_SCRIPT = CLASSIFIER_DIR / "scripts" / "classify_one.py"

MAKEBLASTDB_PATH = os.environ.get("MINIBLAST_MAKEBLASTDB_PATH", "makeblastdb")
BLASTP_PATH = os.environ.get("MINIBLAST_BLASTP_PATH", "blastp")
PYTHON_PATH = os.environ.get("CUTICULOME_CLASSIFIER_PYTHON", "python3")

ALLOWED_ORIGINS = [
    origin.strip()
    for origin in os.environ.get("ALLOWED_ORIGINS", "*").split(",")
    if origin.strip()
]

app = FastAPI(
    title="Cuticulome.db Tools Backend",
    description="Backend service for Cuticulome.db miniBLAST and Cuticular Classifier.",
    version="0.1.0",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=ALLOWED_ORIGINS if ALLOWED_ORIGINS != ["*"] else ["*"],
    allow_credentials=False,
    allow_methods=["*"],
    allow_headers=["*"],
)


class MiniBlastRequest(BaseModel):
    query: str


class ClassifierRequest(BaseModel):
    sequence: str


def run_command(command: list[str], cwd: Path | None = None, timeout: int = 120) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(
            command,
            cwd=str(cwd) if cwd else None,
            text=True,
            capture_output=True,
            check=True,
            timeout=timeout,
        )
    except subprocess.CalledProcessError as error:
        message_parts = [
            f"Command failed: {' '.join(command)}",
            f"STDOUT:\n{error.stdout}" if error.stdout else "",
            f"STDERR:\n{error.stderr}" if error.stderr else "",
        ]
        raise RuntimeError("\n\n".join(part for part in message_parts if part)) from error
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"Command timed out after {timeout} seconds: {' '.join(command)}") from error


def executable_available(command: str) -> bool:
    executable_name = command.split()[0]
    return shutil.which(executable_name) is not None or Path(command).exists()


def clean_protein_sequence(text: str) -> str:
    if not text:
        return ""

    lines = [
        line.strip()
        for line in text.strip().splitlines()
        if not line.strip().startswith(">")
    ]

    return re.sub(r"\s+", "", "".join(lines)).upper().strip()


def validate_protein_sequence(sequence: str) -> None:
    if not sequence:
        raise HTTPException(status_code=400, detail="Please paste a protein sequence.")

    invalid_characters = sorted(set(re.findall(r"[^ACDEFGHIKLMNPQRSTVWYBXZJUO*\-.]", sequence)))

    if invalid_characters:
        raise HTTPException(
            status_code=400,
            detail=f"Invalid character(s) found in sequence: {', '.join(invalid_characters)}",
        )

    if len(sequence) < 20:
        raise HTTPException(
            status_code=400,
            detail="This sequence is very short. Please provide a full or meaningful protein sequence.",
        )


def wrap_sequence(sequence: str, width: int = 80) -> str:
    clean_sequence = re.sub(r"\s+", "", sequence)
    return "\n".join(clean_sequence[index : index + width] for index in range(0, len(clean_sequence), width))


def get_database_connection() -> sqlite3.Connection:
    if not DATABASE_PATH.exists():
        raise RuntimeError(f"Database not found at {DATABASE_PATH}")

    connection = sqlite3.connect(DATABASE_PATH)
    connection.row_factory = sqlite3.Row
    return connection


def load_miniblast_proteins() -> list[dict[str, Any]]:
    with get_database_connection() as connection:
        rows = connection.execute(
            """
            SELECT
                p.id AS protein_id,
                p.protein_name AS protein_name,
                p.standardized_name AS standardized_name,
                p.protein_accession AS accession,
                p.prot_fasta AS prot_fasta,
                p.protein_sequence AS protein_sequence,
                s.genus AS genus,
                s.species AS species,
                s.species_code AS species_code,
                CASE
                    WHEN EXISTS (
                        SELECT 1
                        FROM entries e
                        WHERE e.protein_id = p.id
                          AND e.is_function_defined = 1
                    ) THEN 1
                    ELSE 0
                END AS is_function_defined
            FROM proteins p
            LEFT JOIN species s ON p.species_id = s.id
            WHERE (
                p.prot_fasta IS NOT NULL
                AND TRIM(p.prot_fasta) != ''
            )
            OR (
                p.protein_sequence IS NOT NULL
                AND TRIM(p.protein_sequence) != ''
            )
            """
        ).fetchall()

    proteins: list[dict[str, Any]] = []
    seen_ids: set[int] = set()

    for row in rows:
        protein_id = int(row["protein_id"])

        if protein_id in seen_ids:
            continue

        seen_ids.add(protein_id)

        sequence = clean_protein_sequence(row["protein_sequence"] or "")
        if not sequence:
            sequence = clean_protein_sequence(row["prot_fasta"] or "")

        if not sequence:
            continue

        if re.search(r"[^ACDEFGHIKLMNPQRSTVWYBXZJUO*\-.]", sequence):
            continue

        genus = (row["genus"] or "").strip()
        species_epithet = (row["species"] or "").strip()
        species_name = " ".join(part for part in [genus, species_epithet] if part).strip()

        proteins.append(
            {
                "protein_id": protein_id,
                "protein_name": (row["protein_name"] or "").strip(),
                "standardized_name": (row["standardized_name"] or "").strip(),
                "accession": (row["accession"] or "").strip(),
                "species": species_name or "Unknown species",
                "species_code": (row["species_code"] or "Unknown").strip(),
                "is_function_defined": bool(row["is_function_defined"]),
                "protein_sequence": sequence,
            }
        )

    return proteins


def build_blast_database(proteins: list[dict[str, Any]], temporary_directory: Path) -> Path:
    if not executable_available(MAKEBLASTDB_PATH):
        raise RuntimeError(
            "makeblastdb was not found in PATH. The backend image must include NCBI BLAST+."
        )

    fasta_path = temporary_directory / "all_proteins.fasta"
    database_prefix = temporary_directory / "all_proteins_db"

    fasta_entries = [
        f">{protein['protein_id']}\n{wrap_sequence(protein['protein_sequence'])}"
        for protein in proteins
    ]

    fasta_path.write_text("\n".join(fasta_entries) + "\n", encoding="utf-8")

    run_command(
        [
            MAKEBLASTDB_PATH,
            "-in",
            str(fasta_path),
            "-dbtype",
            "prot",
            "-out",
            str(database_prefix),
        ],
        timeout=180,
    )

    return database_prefix


def run_blastp(query_sequence: str, database_prefix: Path, temporary_directory: Path) -> list[dict[str, Any]]:
    if not executable_available(BLASTP_PATH):
        raise RuntimeError("blastp was not found in PATH. The backend image must include NCBI BLAST+.")

    query_fasta_path = temporary_directory / "query.fasta"
    output_path = temporary_directory / "blast_results.tsv"

    query_fasta_path.write_text(f">query\n{wrap_sequence(query_sequence)}\n", encoding="utf-8")

    run_command(
        [
            BLASTP_PATH,
            "-query",
            str(query_fasta_path),
            "-db",
            str(database_prefix),
            "-out",
            str(output_path),
            "-outfmt",
            "6 sseqid pident length evalue bitscore qcovs",
            "-max_target_seqs",
            "200",
        ],
        timeout=180,
    )

    if not output_path.exists() or output_path.stat().st_size == 0:
        return []

    hits: list[dict[str, Any]] = []

    for line in output_path.read_text(encoding="utf-8").strip().splitlines():
        if not line.strip():
            continue

        subject_id, percent_identity, alignment_length, evalue, bit_score, query_coverage = line.split("\t")

        hits.append(
            {
                "protein_id": int(subject_id),
                "percent_identity": float(percent_identity),
                "alignment_length": int(float(alignment_length)),
                "evalue": float(evalue),
                "bit_score": float(bit_score),
                "query_coverage": float(query_coverage),
            }
        )

    return hits


@app.get("/")
def root() -> dict[str, str]:
    return {
        "service": "Cuticulome.db Tools Backend",
        "status": "ok",
    }


@app.get("/health")
def health() -> dict[str, Any]:
    database_ok = DATABASE_PATH.exists()
    classifier_directory_ok = CLASSIFIER_DIR.exists()
    classifier_script_ok = CLASSIFIER_SCRIPT.exists()

    protein_count = 0
    species_count = 0
    family_count = 0
    database_error = ""

    if database_ok:
        try:
            with get_database_connection() as connection:
                protein_count = int(connection.execute("SELECT COUNT(*) FROM proteins").fetchone()[0])
                species_count = int(connection.execute("SELECT COUNT(*) FROM species").fetchone()[0])
                family_count = int(connection.execute("SELECT COUNT(*) FROM protein_family").fetchone()[0])
        except Exception as error:
            database_ok = False
            database_error = str(error)

    return {
        "database": {
            "ok": database_ok,
            "path": str(DATABASE_PATH),
            "proteinCount": protein_count,
            "speciesCount": species_count,
            "familyCount": family_count,
            "error": database_error,
        },
        "classifier": {
            "directoryOk": classifier_directory_ok,
            "scriptOk": classifier_script_ok,
            "directory": str(CLASSIFIER_DIR),
            "script": str(CLASSIFIER_SCRIPT),
        },
        "executables": {
            "makeblastdb": executable_available(MAKEBLASTDB_PATH),
            "blastp": executable_available(BLASTP_PATH),
            "python": executable_available(PYTHON_PATH),
            "hmmsearch": executable_available("hmmsearch"),
            "hmmscan": executable_available("hmmscan"),
        },
    }


@app.post("/miniblast")
def miniblast(request: MiniBlastRequest) -> dict[str, Any]:
    query_sequence = clean_protein_sequence(request.query)
    validate_protein_sequence(query_sequence)

    proteins = load_miniblast_proteins()

    if not proteins:
        raise HTTPException(status_code=500, detail="No protein sequences were found in the database.")

    temporary_directory = Path(tempfile.mkdtemp(prefix="cuticulome-miniblast-"))

    try:
        database_prefix = build_blast_database(proteins, temporary_directory)
        blast_hits = run_blastp(query_sequence, database_prefix, temporary_directory)

        proteins_by_id = {protein["protein_id"]: protein for protein in proteins}

        hits: list[dict[str, Any]] = []

        for hit in blast_hits:
            protein = proteins_by_id.get(hit["protein_id"])

            if not protein:
                continue

            hits.append(
                {
                    "proteinId": protein["protein_id"],
                    "status": "Function-defined"
                    if protein["is_function_defined"]
                    else "Non-function-defined",
                    "protein": protein["standardized_name"]
                    or protein["protein_name"]
                    or f"Protein {protein['protein_id']}",
                    "accession": protein["accession"] or "No accession available",
                    "species": protein["species"],
                    "speciesCode": protein["species_code"],
                    "percentIdentity": hit["percent_identity"],
                    "queryCoverage": hit["query_coverage"],
                    "alignmentLength": hit["alignment_length"],
                    "evalue": hit["evalue"],
                    "bitScore": hit["bit_score"],
                }
            )

        hits.sort(
            key=lambda hit: (
                -hit["bitScore"],
                -hit["percentIdentity"],
                -hit["queryCoverage"],
                hit["evalue"],
            )
        )

        return {
            "queryLength": len(query_sequence),
            "databaseProteinCount": len(proteins),
            "hitCount": len(hits),
            "hits": hits,
        }
    except HTTPException:
        raise
    except Exception as error:
        raise HTTPException(status_code=500, detail=str(error)) from error
    finally:
        shutil.rmtree(temporary_directory, ignore_errors=True)


def extract_classifier_sequence(user_input: str) -> str:
    trimmed_input = user_input.strip()

    if not trimmed_input:
        raise HTTPException(status_code=400, detail="Please paste an amino acid sequence first.")

    fasta_headers = [
        line for line in trimmed_input.splitlines() if line.strip().startswith(">")
    ]

    if len(fasta_headers) > 1:
        raise HTTPException(status_code=400, detail="Please submit only one protein sequence at a time.")

    sequence_lines = [
        line.strip()
        for line in trimmed_input.splitlines()
        if not line.strip().startswith(">")
    ]

    sequence = re.sub(r"\s+", "", "".join(sequence_lines)).upper()

    if sequence.endswith("*"):
        sequence = sequence[:-1]

    validate_protein_sequence(sequence)

    return sequence


def confidence_label(confidence: str) -> str:
    labels = {
        "strong": "Strong",
        "ambiguous": "Ambiguous",
        "weak": "Weak / unsupported",
        "none": "No confident classification",
    }

    return labels.get(confidence, confidence)


def hit_passes_display_threshold(hit: dict[str, Any]) -> bool:
    return (
        float(hit.get("evalue", 1)) <= 1e-5
        and float(hit.get("bitscore", 0)) >= 25
        and float(hit.get("model_coverage", 0)) >= 0.3
    )


def secondary_hit_sentence(result: dict[str, Any]) -> str:
    all_hits = result.get("all_hits") or []

    if len(all_hits) < 2:
        return ""

    second_hit = all_hits[1]

    if not hit_passes_display_threshold(second_hit):
        return ""

    return (
        f" A lower-scoring additional hit was also detected against {second_hit.get('model', 'another model')} "
        f"(E-value {float(second_hit.get('evalue', 0)):.2e}, bit score "
        f"{float(second_hit.get('bitscore', 0)):.1f}). Check the full HMM hit table below if "
        "this classification needs careful review."
    )


def make_interpretation(result: dict[str, Any]) -> str:
    confidence = result.get("confidence", "none")
    prediction = result.get("prediction", "Unclassified")
    best_hit = result.get("best_hit")
    note = result.get("note")

    if not best_hit or confidence == "none":
        return (
            "No convincing match was found against the current Cuticulome.db classifier models. "
            "This sequence may belong to a family that is not covered yet, or it may not be a cuticular protein."
        )

    secondary_note = secondary_hit_sentence(result)

    if confidence == "strong":
        return (
            f"This sequence is classified as {prediction}. The strongest match was "
            f"{best_hit.get('model', 'unknown model')}, with an E-value of "
            f"{float(best_hit.get('evalue', 0)):.2e}, a bit score of "
            f"{float(best_hit.get('bitscore', 0)):.1f}, "
            f"{float(best_hit.get('model_coverage', 0)) * 100:.1f}% model coverage, and "
            f"{float(best_hit.get('query_coverage', 0)) * 100:.1f}% query coverage."
            f"{secondary_note}"
        )

    if confidence == "ambiguous":
        return (
            "This sequence has classifier support, but the result is not clean-cut. "
            f"The best match was {best_hit.get('model', 'unknown model')}, but another related classifier "
            "produced a similar score. Manual inspection is recommended before assigning a final family label."
            f"{secondary_note}"
        )

    if confidence == "weak":
        return (
            f"The closest HMM match was {best_hit.get('model', 'unknown model')}, but the hit did not pass "
            "the current confidence thresholds. Treat this as unsupported for now, or inspect it manually if "
            f"there is other biological evidence.{secondary_note}"
        )

    return note or "Classifier finished, but no interpretation was available."


def parse_classifier_json(stdout: str) -> dict[str, Any]:
    trimmed_stdout = stdout.strip()

    try:
        return json.loads(trimmed_stdout)
    except json.JSONDecodeError:
        json_start = trimmed_stdout.find("{")
        json_end = trimmed_stdout.rfind("}")

        if json_start == -1 or json_end == -1 or json_end <= json_start:
            raise RuntimeError("The classifier ran, but the result could not be read as JSON.")

        return json.loads(trimmed_stdout[json_start : json_end + 1])


def normalize_classifier_result(result: dict[str, Any]) -> dict[str, Any]:
    return {
        "prediction": result.get("prediction") or "Unclassified",
        "confidence": result.get("confidence") or "none",
        "best_hit": result.get("best_hit"),
        "all_hits": result.get("all_hits") if isinstance(result.get("all_hits"), list) else [],
        "note": result.get("note"),
    }


@app.post("/classifier")
def classifier(request: ClassifierRequest) -> dict[str, Any]:
    sequence = extract_classifier_sequence(request.sequence)

    if not CLASSIFIER_DIR.exists():
        raise HTTPException(status_code=500, detail=f"Classifier directory not found: {CLASSIFIER_DIR}")

    if not CLASSIFIER_SCRIPT.exists():
        raise HTTPException(status_code=500, detail=f"Classifier script not found: {CLASSIFIER_SCRIPT}")

    if not executable_available(PYTHON_PATH):
        raise HTTPException(status_code=500, detail=f"Python executable not found: {PYTHON_PATH}")

    temporary_directory = Path(tempfile.mkdtemp(prefix="cuticulome-classifier-"))

    try:
        query_id = f"query_{uuid.uuid4().hex[:8]}"
        fasta_path = temporary_directory / f"{query_id}.faa"
        fasta_path.write_text(f">{query_id}\n{sequence}\n", encoding="utf-8")

        completed = run_command(
            [
                PYTHON_PATH,
                "scripts/classify_one.py",
                "--fasta",
                str(fasta_path),
                "--outdir",
                str(temporary_directory),
                "--json",
            ],
            cwd=CLASSIFIER_DIR,
            timeout=180,
        )

        raw_result = normalize_classifier_result(parse_classifier_json(completed.stdout))

        return {
            **raw_result,
            "queryLength": len(sequence),
            "confidenceLabel": confidence_label(raw_result["confidence"]),
            "interpretation": make_interpretation(raw_result),
        }
    except HTTPException:
        raise
    except Exception as error:
        raise HTTPException(status_code=500, detail=str(error)) from error
    finally:
        shutil.rmtree(temporary_directory, ignore_errors=True)

