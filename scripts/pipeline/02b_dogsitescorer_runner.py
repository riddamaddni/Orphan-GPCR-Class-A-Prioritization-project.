import os
import time
import requests
import pandas as pd

RESULTS_DIR   = "data/dogsitescorer_results"
FILTER_CSV    = "data/plddt_filter_results.csv"
STRUCTURES_DIR = "Structures"

API_BASE = "https://proteins.plus/api"
PDB_UPLOAD_URL = f"{API_BASE}/pdb_files_rest"
DOGSITE_URL = f"{API_BASE}/dogsite_rest"
MAX_WAIT = 600
POLL_INTERVAL = 15
REQUEST_TIMEOUT = 120


def upload_pdb(pdb_path):
    with open(pdb_path, "rb") as f:
        resp = requests.post(
            PDB_UPLOAD_URL,
            files={"pdb_file[pathvar]": f},
            headers={"Accept": "application/json"},
            timeout=REQUEST_TIMEOUT,
        )
    resp.raise_for_status()
    data = resp.json()

    if resp.status_code == 202:
        location = data.get("location")
        if not location:
            print(f"    No location in upload response: {data}")
            return None
        if not location.startswith("http"):
            location = f"https://proteins.plus{location}"

        elapsed = 0
        while elapsed < MAX_WAIT:
            time.sleep(POLL_INTERVAL)
            elapsed += POLL_INTERVAL
            try:
                poll_resp = requests.get(location, headers={"Accept": "application/json"}, timeout=REQUEST_TIMEOUT)
            except requests.exceptions.Timeout:
                print(f"    PDB upload poll timed out, retrying... ({elapsed}s)")
                continue
            if poll_resp.status_code == 200:
                poll_data = poll_resp.json()
                pdb_id = poll_data.get("id") or poll_data.get("pdbCode")
                if pdb_id:
                    return str(pdb_id)
                print(f"    PDB loaded but no ID found: {poll_data}")
                return None
            print(f"    Waiting for PDB upload... ({elapsed}s)")
        print(f"    PDB upload timed out")
        return None

    pdb_id = data.get("id") or data.get("pdbCode")
    if not pdb_id:
        print(f"    No PDB ID in upload response: {data}")
        return None
    return str(pdb_id)


def submit_job(pdb_id):
    payload = {
        "dogsite": {
            "pdbCode": pdb_id,
            "analysisDetail": "1",
            "bindingSitePredictionGranularity": "1",
            "ligand": "",
            "chain": "",
        }
    }
    resp = requests.post(
        DOGSITE_URL,
        json=payload,
        headers={
            "Accept": "application/json",
            "Content-Type": "application/json",
        },
        timeout=REQUEST_TIMEOUT,
    )
    resp.raise_for_status()
    return resp.json()


def poll_job(job_url):
    elapsed = 0
    while elapsed < MAX_WAIT:
        try:
            resp = requests.get(job_url, headers={"Accept": "application/json"}, timeout=REQUEST_TIMEOUT)
        except requests.exceptions.Timeout:
            print(f"    Job poll timed out, retrying... ({elapsed}s)")
            time.sleep(POLL_INTERVAL)
            elapsed += POLL_INTERVAL
            continue
        if resp.status_code == 200:
            data = resp.json()
            if data.get("status_code") == 200:
                return data
            if data.get("status_code") == 400:
                print(f"    Job failed: {data.get('message', data)}")
                return None
        time.sleep(POLL_INTERVAL)
        elapsed += POLL_INTERVAL
        print(f"    Waiting... ({elapsed}s)")
    print(f"    Timed out after {MAX_WAIT}s")
    return None


def download_result_table(job_data, output_dir, uniprot_id):
    result_table_url = job_data.get("result_table")
    if not result_table_url:
        print(f"    No result_table URL in response")
        return False

    if not result_table_url.startswith("http"):
        result_table_url = f"https://proteins.plus{result_table_url}"

    resp = requests.get(result_table_url, timeout=REQUEST_TIMEOUT)
    if resp.status_code != 200:
        print(f"    Failed to download result_table: HTTP {resp.status_code}")
        return False

    os.makedirs(output_dir, exist_ok=True)
    outpath = os.path.join(output_dir, f"{uniprot_id}_desc.txt")
    with open(outpath, "w") as f:
        f.write(resp.text)
    return True


def run():
    if not os.path.exists(FILTER_CSV):
        print(f"ERROR: {FILTER_CSV} not found. Run 02_plddt_filter.py first.")
        return

    df = pd.read_csv(FILTER_CSV)
    passed = df[df["Status"].str.startswith("PASS")]
    print(f"Found {len(passed)} proteins that passed pLDDT filter\n")

    os.makedirs(RESULTS_DIR, exist_ok=True)

    success = 0
    failed = []

    for _, row in passed.iterrows():
        uniprot_id = row["UniProt_ID"]
        pdb_file = row["PDB_File"]
        pdb_path = os.path.join(STRUCTURES_DIR, pdb_file)

        out_dir = os.path.join(RESULTS_DIR, uniprot_id)

        if os.path.exists(out_dir) and any(
            f.endswith("_desc.txt") for f in os.listdir(out_dir)
        ):
            print(f"[SKIP] {uniprot_id} — already has desc file")
            success += 1
            continue

        if not os.path.exists(pdb_path):
            print(f"[MISSING] {uniprot_id} — PDB file not found: {pdb_path}")
            failed.append(uniprot_id)
            continue

        print(f"[SUBMIT] {uniprot_id} ({pdb_file})")
        ok = False
        for attempt in range(1, 4):
            try:
                pdb_id = upload_pdb(pdb_path)
                if pdb_id is None:
                    break
                print(f"    PDB uploaded, ID: {pdb_id}")

                job = submit_job(pdb_id)
                job_url = job.get("location")
                if not job_url:
                    print(f"    No job location in response: {job}")
                    break

                if not job_url.startswith("http"):
                    job_url = f"https://proteins.plus{job_url}"

                print(f"    Job submitted: {job_url}")
                result = poll_job(job_url)

                if result is None:
                    break

                if download_result_table(result, out_dir, uniprot_id):
                    print(f"    [OK] {uniprot_id} — desc file saved")
                    success += 1
                    ok = True
                break

            except requests.exceptions.RequestException as e:
                print(f"    [ERROR] {uniprot_id} (attempt {attempt}/3): {e}")
                if attempt < 3:
                    time.sleep(10)
                continue

        if not ok and uniprot_id not in failed:
            failed.append(uniprot_id)

        time.sleep(2)

    print(f"\n{'─'*60}")
    print(f"DoGSiteScorer Results")
    print(f"{'─'*60}")
    print(f"Success: {success} / {len(passed)}")
    if failed:
        print(f"Failed:  {', '.join(failed)}")
    print(f"Results saved to: {RESULTS_DIR}/")


if __name__ == "__main__":
    run()
