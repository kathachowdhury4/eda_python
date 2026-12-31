"""Re-test delivered modules directly from their exact archived Python source."""
import argparse,collections,json,pathlib,zipfile
from eda.catalog import hash_value
def verify(path):
    counts=collections.Counter();seen=set();hashes=set()
    with zipfile.ZipFile(path) as z:
        files=[f for f in z.namelist() if f.startswith("eda_python/model_files/eda_") and f.endswith(".py")]
        for name in files:
            ns={"__name__":"model_files."+pathlib.Path(name).stem};exec(compile(z.read(name),name,"exec"),ns)
            c=ns["validate"]();aid=c["allocation_id"];assert aid not in seen and c["module_contract"]=="passed";seen.add(aid);counts["contract_pass"]+=1
            counts[c["status"]]+=1
            if c["passed"] is True:
                key=c["family_id"],c["input_hash"];assert key not in hashes;hashes.add(key);counts["numerical_pass"]+=1
            elif c["passed"] is False:counts["numerical_fail"]+=1
            else:counts["numerical_not_run"]+=1
        assert len(seen)==80000 and z.testzip() is None
    return dict(counts,unique_configurations_numerically_passed=len(hashes),model_python_files=len(seen),archive_integrity="passed",qualification="not_qualified")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("zip");p.add_argument("--summary",required=True);a=p.parse_args();s=verify(a.zip);pathlib.Path(a.summary).write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2));raise SystemExit(bool(s.get("numerical_fail")))
