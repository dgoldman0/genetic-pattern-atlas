"""Offline recount of the evidence behind the mini-Y report, including shared witnesses."""
from collections import Counter, defaultdict
import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXAMPLE = ("rcl_bbcb9a6d14640500:h2", "rcl_e05662e6ad3f66f7:h1",
           "rcl_c15666f7f6c11715:h1", "rcl_448766def486da7a:h1")


def check(test, message):
    if not test:
        raise ValueError(message)


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def compact():
    main = HERE/"mini_y.json"
    summary = json.loads(main.read_bytes())
    support = json.loads((HERE/"mini_y_support.json").read_bytes())
    check(digest(main) == support["summary"], "Unexpected study summary")
    check(digest(HERE/"mini_y_support.py") == support["code"], "Support code mismatch")
    check(digest(HERE/"MINI_Y_SUPPORT.md") == support["plan"], "Support design mismatch")
    check(summary["controls"] == support["exchanges"] == 199, "Control count mismatch")
    for k, arm in summary["arms"].items():
        hist = {int(i): n for i, n in support["histograms"][k].items()}
        result = arm["result"]
        check(sum(hist.values()) == arm["discovery"]["nominated"], "Incomplete nominations")
        check(sum(hist.values())-hist.get(0, 0) == result["fragments"], "Wrong fragment count")
        check(sum(i*n for i, n in hist.items()) == sum(result[c] for c in ("wins", "ties", "losses")),
              "Wrong comparison count")
    for key, panel in support["panels"].items():
        for label, row in panel["recurrence"].items():
            check(row["value"] == summary["census"][key]["triples"][label], "Census changed")
            check(0 <= row["at_least"] <= 199 and not row["missing"], "Invalid recurrence controls")
    return summary, support


def concentration(panel, earlier):
    """Count each triple once and each contributing evaluation row or site once."""
    train, test = defaultdict(set), defaultdict(set)
    for index, (role, site, period, hits) in enumerate(panel["observations"]):
        for group in combinations(hits, 3):
            if len({panel["chrom"][j] for j in group}) == 3:
                (train if role else test)[group].add((index, site, period))
    contributors = []
    for group in train.keys() & test.keys():
        people = {(i, s) for i, s, t in test[group]
                  if not earlier or any(k != s and h < t for _, k, h in train[group])}
        if people:
            contributors.append(people)
    freq = Counter(person for people in contributors for person in people)
    leader = min(freq, key=lambda x: (-freq[x], x)) if freq else None
    return dict(triples=len(contributors), witnesses=len(freq), sites=len({s for _, s in freq}),
                largest=max(freq.values(), default=0), site=leader and leader[1],
                without_leader=sum(bool(group - {leader}) for group in contributors),
                multiple=sum(len(group) > 1 for group in contributors))


def verify(folder):
    summary, support = compact()
    check(digest(folder/"summary.json") == support["summary"], "Archive summary mismatch")
    ledger = folder/"evidence.json.gz"
    check(digest(ledger) == summary["evidence_sha256"], "Wrong archive")
    with gzip.open(ledger) as f:
        data = json.load(f)
    for k, arm in data["arms"].items():
        counts = Counter(str(len(x["rows"])) for x in arm["outcomes"])
        check(counts == support["histograms"][k], "Repetition mismatch")
    for name, panel in data["panels"].items():
        for key in ("both", "earlier_to_later"):
            result = concentration(panel, key == "earlier_to_later")
            check(result["triples"] == summary["census"][name]["triples"][key], "Transfer mismatch")
            print(name, key, result)
        present = [k in panel["keys"] for k in EXAMPLE]
        check(present[:2] == support["panels"][name]["example"]["present"], "Wrong example")
        if all(present):
            indices = [panel["keys"].index(k) for k in EXAMPLE]
            for n in (2, 4):
                groups = [(role, site, period) for role, site, period, hits in panel["observations"]
                          if set(indices[:n]) <= set(hits)]
                print("Example chromosomes", [panel["chrom"][j] for j in indices[:n]], groups)
    return summary["decision"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    print(verify(parser.parse_args().archive))
