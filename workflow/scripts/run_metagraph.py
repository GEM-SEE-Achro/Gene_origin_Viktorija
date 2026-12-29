#!/usr/bin/env python3
import requests
import time
from Bio import SeqIO
import sys
import os
import json
import fcntl
from concurrent.futures import ThreadPoolExecutor

# Input and output files
fasta_file = snakemake.input.cogv
output_file = snakemake.output.res

# Extract parameters
disc_threshold = snakemake.params.discovery_threshold
min_match = snakemake.params.min_exact_match
labels = snakemake.params.node_labels
parallel = snakemake.params.parallel

sequences = []
sequences_ids = []
for record in SeqIO.parse(fasta_file, "fasta"):
    sequences.append(str(record.seq))
    sequences_ids.append(record.id)

API = "https://metagraph.ethz.ch:8081"

# Retries while the server answers HTTP 429 (too many requests), and the first wait in seconds
MAX_RETRIES = 6
RETRY_WAIT = 10

# Seconds to wait for a connection and for an answer; without this requests waits forever
REQUEST_TIMEOUT = (10, 300)

# How long one search may take on the server. High because a search can sit in the server queue for
# hours, and giving up on a queued search only sends it to the back of that queue.
SEARCH_DEADLINE = 21600

# How often to ask whether the search is done; the wait grows while it is only queued
STATUS_POLL_FIRST = 5
STATUS_POLL_MAX = 60

# Status checks that may fail in a row before the search is given up
MAX_STATUS_ERRORS = 20

# How many times a failed gene is searched again from the start, and the first wait between attempts
GENE_ATTEMPTS = 3
GENE_RETRY_WAIT = 30

# How many times the results of a finished search are downloaded again before the search is lost
RESULT_ATTEMPTS = 3
RESULT_RETRY_WAIT = 30


# Submit a search, retrying with longer waits while the server answers HTTP 429
def submit_with_retry(payload, sequence_id):
    wait = RETRY_WAIT
    for attempt in range(MAX_RETRIES + 1):
        response = requests.post(f"{API}/search", json=payload, timeout=REQUEST_TIMEOUT)
        if response.status_code != 429 or attempt == MAX_RETRIES:
            return response
        # Use the server's Retry-After time if it gives one, otherwise wait longer after each try
        retry_after = response.headers.get("Retry-After", "")
        pause = int(retry_after) if retry_after.isdigit() else wait
        print(f"  {sequence_id}: HTTP 429 (too many requests), retrying in {pause} s", flush=True)
        time.sleep(pause)
        wait *= 2


# Query the Metagraph databases with a sequence; returns the search id and the token to cancel it
def query_metagraph(sequence, sequence_id):
    params = {"discovery_threshold": disc_threshold, "min_exact_match": min_match}
    response = submit_with_retry(
        {
            "queries": [
                {"db": "sra-microbe", "q": sequence, "params": params},
                {"db": "refseq", "q": sequence, "params": params},
                {"db": "sra-logan-chunks", "q": sequence,
                 "params": {**params, "node_labels": labels}},
            ],
            "search_name": f"{sequence_id} search"
        },
        sequence_id
    )

    print(f"  {sequence_id}: HTTP {response.status_code}", flush=True)
    response.raise_for_status()
    response_data = response.json()

    if "search_id" not in response_data:
        print(f"  Response: {json.dumps(response_data)[:300]}", flush=True)
        raise RuntimeError(f"No search_id in response for {sequence_id}")

    # The token only comes with this answer; the server never hands it out again
    return response_data["search_id"], response_data.get("access_token")


# Drop a search we have given up on, so it stops holding its place in the server queue
def cancel_search(search_id, access_token, sequence_id):
    if not access_token:
        print(f"  {sequence_id}: no access token, cannot cancel search {search_id}", flush=True)
        return

    try:
        response = requests.post(f"{API}/search/{search_id}/cancel",
            headers={"X-Access-Token": access_token}, timeout=REQUEST_TIMEOUT)
        print(f"  {sequence_id}: cancelled search {search_id} (HTTP {response.status_code})", flush=True)
    except Exception as e:
        print(f"  {sequence_id}: could not cancel search {search_id}: {e}", flush=True)


# Wait until the search is done and return its final status
def monitor_search(search_id, sequence_id):
    deadline = time.monotonic() + SEARCH_DEADLINE
    errors = 0
    poll = STATUS_POLL_FIRST
    last_position = None
    while time.monotonic() < deadline:
        try:
            response = requests.get(f"{API}/search/{search_id}/status", timeout=REQUEST_TIMEOUT)
            response.raise_for_status()
            status = response.json()
            errors = 0

            if status['status'] in ['done', 'completed', 'failed']:
                return status['status']

            # The search ends with its slowest database, so report that one's place in the queue
            positions = [db.get('queue_position') for db in status.get('per_db', {}).values()]
            position = max([p for p in positions if p is not None], default=None)
            if position != last_position:
                if position is not None:
                    print(f"  {sequence_id}: queued, position {position}", flush=True)
                last_position = position
                poll = STATUS_POLL_FIRST

        except Exception as e:
            errors += 1
            print(f"  {sequence_id}: error in status check ({errors} in a row): {e}", flush=True)
            if errors >= MAX_STATUS_ERRORS:
                return 'failed'

        time.sleep(poll)
        poll = min(poll * 2, STATUS_POLL_MAX)

    return 'timeout'


# Download the results; retried on its own because losing them would cost the whole search
def get_results(search_id, sequence_id):
    for attempt in range(1, RESULT_ATTEMPTS + 1):
        try:
            response = requests.get(f"{API}/search/{search_id}/results", timeout=REQUEST_TIMEOUT)
            response.raise_for_status()
            return response.json()
        except Exception as e:
            print(f"  {sequence_id}: downloading results failed "
                  f"({attempt} of {RESULT_ATTEMPTS}): {e}", flush=True)
            if attempt == RESULT_ATTEMPTS:
                raise
            time.sleep(RESULT_RETRY_WAIT)


# Submit one gene, wait for it and fetch the results; raises so the caller can search it again
def search_gene_once(seq, seq_id):
    search_id, access_token = query_metagraph(seq, seq_id)

    try:
        status = monitor_search(search_id, seq_id)
        if status in ['failed', 'timeout']:
            raise RuntimeError(f"search {search_id} ended with status '{status}'")

        return {"query_id": seq_id, "search_id": search_id,
                "raw_results": get_results(search_id, seq_id)}

    except Exception:
        cancel_search(search_id, access_token, seq_id)
        raise


# Search one gene, trying again when the server or the connection fails
def search_gene(seq, seq_id):
    wait = GENE_RETRY_WAIT
    for attempt in range(1, GENE_ATTEMPTS + 1):
        try:
            return search_gene_once(seq, seq_id)
        except Exception as e:
            print(f"  {seq_id}: attempt {attempt} of {GENE_ATTEMPTS} failed: {e}", flush=True)
            if attempt < GENE_ATTEMPTS:
                print(f"  {seq_id}: searching again in {wait} s", flush=True)
                time.sleep(wait)
                wait *= 2

    return None


# Only one sample queries the public server at a time: several at once fill its queue with our own
# requests, and then all of them wait behind each other.
lock_path = os.path.join(snakemake.resources.tmpdir, "metagraph_api.lock")
with open(lock_path, "w") as lock_file:
    print(f"Waiting for the MetaGraph lock: {lock_path}", flush=True)
    fcntl.flock(lock_file, fcntl.LOCK_EX)
    print(f"Searching {len(sequences)} genes, {parallel} at a time", flush=True)

    with ThreadPoolExecutor(max_workers=parallel) as pool:
        outcomes = list(pool.map(search_gene, sequences, sequences_ids))

all_results = [entry for entry in outcomes if entry is not None]
failed_ids = [seq_id for seq_id, entry in zip(sequences_ids, outcomes) if entry is None]

# Stop instead of writing results that quietly miss a gene: the report could not then tell
# "not found anywhere" from "never asked".
if failed_ids:
    sys.exit(f"{len(failed_ids)} of {len(sequences)} MetaGraph queries failed after "
             f"{GENE_ATTEMPTS} attempts, no results written: {', '.join(failed_ids)}. "
             "See the messages above.")

with open(output_file, "w") as f:
    json.dump(all_results, f)
