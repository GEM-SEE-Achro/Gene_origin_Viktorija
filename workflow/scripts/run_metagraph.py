#!/usr/bin/env python3
import requests
import time
from Bio import SeqIO
import sys
import json
import requests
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

# Metagraph API interaction functions
# How often to retry a search the server refused with HTTP 429 (too many requests), and the first wait in seconds
MAX_RETRIES = 6
RETRY_WAIT = 10

# Seconds to wait for a connection and for an answer. Without this requests waits forever, so a
# connection that stalls hangs the whole step with no error and no way to notice it.
REQUEST_TIMEOUT = (10, 300)

# How long one gene's search may take on the server before it is given up as hung. A gene itself
# takes about three minutes, but it can wait far longer in the server queue, and a search that is
# only queued is not hung: giving up on it and asking again just sends it to the back of the queue.
# A connection that really stalls is caught by REQUEST_TIMEOUT instead, which is why this is high.
SEARCH_DEADLINE = 21600
# How often to ask the server whether the search is done
STATUS_POLL = 5
# How many status checks in a row may fail before the search is given up: without this a server that
# answers nothing but errors would be asked until the deadline, which is most of an hour wasted
MAX_STATUS_ERRORS = 20

# How many times a failed gene is searched again from the start, and the first wait between attempts
GENE_ATTEMPTS = 3
GENE_RETRY_WAIT = 30

# Submit a search, retrying with longer waits while the server answers HTTP 429 (too many requests)
def submit_with_retry(payload, sequence_id):
    wait = RETRY_WAIT
    for attempt in range(MAX_RETRIES + 1):
        response = requests.post("https://metagraph.ethz.ch:8081/search", json=payload,
            timeout=REQUEST_TIMEOUT)
        if response.status_code != 429 or attempt == MAX_RETRIES:
            return response
        # Use the server's Retry-After time if it gives one, otherwise wait longer after each try
        retry_after = response.headers.get("Retry-After", "")
        pause = int(retry_after) if retry_after.isdigit() else wait
        print(f"  {sequence_id}: HTTP 429 (too many requests), retrying in {pause} s", flush=True)
        time.sleep(pause)
        wait *= 2

# Query Metagraph databases with a sequence and return the search_id
def query_metagraph(sequence, sequence_id):
    response = submit_with_retry(
        {
            "queries": [
                {
                    "db": "sra-microbe",
                    "q": sequence,
                    "params":  {
                        "discovery_threshold" : disc_threshold,
                        "min_exact_match" : min_match
                    }
                },
                {
                    "db": "refseq",
                    "q": sequence,
                    "params":  {
                        "discovery_threshold" : disc_threshold,
                        "min_exact_match" : min_match
                    }
                },
                {
                    "db": "sra-logan-chunks",
                    "q": sequence,
                    "params":  {
                        "discovery_threshold" : disc_threshold,
                        "min_exact_match" : min_match,
                        "node_labels" : labels
                    }
                },
            ],
            "search_name": f"{sequence_id} search"
        },
        sequence_id
    )

    print(f"  {sequence_id}: HTTP {response.status_code}", flush=True)
    response_data = response.json()

    if "search_id" not in response_data:
        print(f"  Response: {json.dumps(response_data)[:300]}", flush=True)
        raise RuntimeError(f"No search_id in response for {sequence_id}")

    # The token comes with the answer and is the only way to cancel the search later: the server
    # does not hand it out again, so a search whose token is thrown away can never be called off.
    return response_data["search_id"], response_data.get("access_token")

# Tell the server to drop a search we have given up on. An abandoned search keeps its place in the
# server queue, so without this every retry makes the queue longer for everyone, ourselves included.
def cancel_search(search_id, access_token, sequence_id):
    if not access_token:
        print(f"  {sequence_id}: no access token, cannot cancel search {search_id}", flush=True)
        return

    try:
        response = requests.post(
            f"https://metagraph.ethz.ch:8081/search/{search_id}/cancel",
            headers={"X-Access-Token": access_token},
            timeout=REQUEST_TIMEOUT,
        )
        print(f"  {sequence_id}: cancelled search {search_id} (HTTP {response.status_code})", flush=True)
    except Exception as e:
        print(f"  {sequence_id}: could not cancel search {search_id}: {e}", flush=True)

# Monitor the search status until it is done, then return the final status. Gives up after
# SEARCH_DEADLINE: without it a search that the server never finishes is waited for forever.
def monitor_search(search_id, sequence_id):
    deadline = time.monotonic() + SEARCH_DEADLINE
    errors = 0
    while time.monotonic() < deadline:
        try:
            status = requests.get(
                f"https://metagraph.ethz.ch:8081/search/{search_id}/status",
                timeout=REQUEST_TIMEOUT,
            ).json()
            errors = 0

            if status['status'] in ['done', 'completed', 'failed']:
                return status['status']

        except Exception as e:
            errors += 1
            print(f"  {sequence_id}: error in status check ({errors} in a row): {e}", flush=True)
            if errors >= MAX_STATUS_ERRORS:
                return 'failed'

        time.sleep(STATUS_POLL)

    return 'timeout'

# Get the results of a completed search
def get_results(search_id):
    results = requests.get(
        f"https://metagraph.ethz.ch:8081/search/{search_id}/results",
        timeout=REQUEST_TIMEOUT,
    ).json()

    return results

# Search one gene once: submit it, wait until the search is done and fetch the results.
# Raises if any of the three steps fails, so the caller can search the gene again.
def search_gene_once(seq, seq_id):
    search_id, access_token = query_metagraph(seq, seq_id)

    try:
        status = monitor_search(search_id, seq_id)
        if status in ['failed', 'timeout']:
            raise RuntimeError(f"search {search_id} ended with status '{status}'")

        return {"query_id": seq_id, "search_id": search_id, "raw_results": get_results(search_id)}

    except Exception:
        # Give the queue slot back before the gene is searched again
        cancel_search(search_id, access_token, seq_id)
        raise

# Search one gene, trying again when the server or the connection fails. Returns the result entry,
# or None when every attempt failed; a gene is never dropped without being searched again first.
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

# Search up to `parallel` genes at the same time: when one search finishes, the next gene is submitted
with ThreadPoolExecutor(max_workers=parallel) as pool:
    outcomes = list(pool.map(search_gene, sequences, sequences_ids))

all_results = [entry for entry in outcomes if entry is not None]
failed_ids = [seq_id for seq_id, entry in zip(sequences_ids, outcomes) if entry is None]

# A gene that still fails after every attempt is not written off quietly: the results would silently
# miss it and the report could not tell "not found anywhere" from "never asked". Stop instead, so
# Snakemake marks this step as failed and the run can be repeated once the server answers again.
if failed_ids:
    sys.exit(f"{len(failed_ids)} of {len(sequences)} MetaGraph queries failed after "
             f"{GENE_ATTEMPTS} attempts, no results written: {', '.join(failed_ids)}. "
             "See the messages above.")

with open(output_file, "w") as f:
    json.dump(all_results, f, indent=2)
