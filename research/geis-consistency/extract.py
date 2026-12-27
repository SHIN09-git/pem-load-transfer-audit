"""Select GEIS current-hold spectra from the unmodified Zenodo archive."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import zipfile

BASE = Path(__file__).resolve().parent
STAGES = BASE.parents[1]/"02_processed"/"stages.csv"
TABLE = BASE/"data"/"geis.csv"
ARCHIVE = "ef15233374ece3af33a3f876a80d8a7c38c965dff122b884c6ebd39f391952e4"
PHASES = {"GEIS_12A","GEIS_1A"}


def select(z, output):
    assert hashlib.sha256(STAGES.read_bytes()).hexdigest() == (
        "a6b2762eac732897e29a829457c1943d479d2f1ad106b1745ddbf65667579dee")
    with STAGES.open(encoding="utf-8-sig",newline="") as f:
        stages = {(r["mea"],r["phase"],r["counter"]):r for r in csv.DictReader(f)
                  if r["phase"] in PHASES}
    assert len(stages)==1104
    writer = csv.writer(output,lineterminator="\n")
    writer.writerow(("mea","phase","cycle","segment","source_row","t_s","freq_Hz","abs_Z_ohm","angle_deg"))
    total = 0
    for mea in ("PtC","PtBlack","PtNano","Reference"):
        count = 0
        seen = {}
        with z.open(mea+"_dataset.csv") as file:
            rows = csv.reader(io.TextIOWrapper(file,encoding="utf-8",newline=""))
            header = next(rows)
            assert [header[k] for k in (0,4,5,6,11,12)] == [
                "elapsed time in s","freq in Hz","Z_magnitude in Ohm","Z_phase in deg",
                "measurement_type","measurement_type_counter"]
            index = 0
            for row in rows:
                if not row:
                    continue
                index += 1
                if row[11] not in PHASES:
                    continue
                phase,cycle = row[11:13]
                stage = stages[mea,phase,cycle]
                sid = stage["segment_id"]
                assert int(stage["first_row"]) <= index <= int(stage["last_row"])
                assert float(stage["start_s"]) <= float(row[0]) <= float(stage["end_s"])
                assert float(row[4])>0 and float(row[5])>0 and abs(float(row[6]))<=180
                seen[sid] = seen.get(sid,0)+1
                count += 1
                writer.writerow([mea,phase,cycle,sid,index,row[0],*row[4:7]])
        assert len(seen)==276 and set(seen.values())=={23}
        print(mea,index,count,flush=True)
        total += index
    assert total == 23764321


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive",type=Path)
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    with args.archive.open("rb") as file:
        assert hashlib.file_digest(file,"sha256").hexdigest() == ARCHIVE
    with io.StringIO() as text, zipfile.ZipFile(args.archive) as z:
        select(z,text)
        data = text.getvalue().encode("utf8")
    if args.check:
        assert TABLE.read_bytes()==data
    else:
        TABLE.parent.mkdir(exist_ok=True)
        TABLE.write_bytes(data)
    print(len(data),hashlib.sha256(data).hexdigest())
