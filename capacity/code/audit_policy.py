"""Verify a supplemental-authority policy through a separate source/ledger calculation."""
from pathlib import Path
import argparse,subprocess,sys,tempfile,shutil
BASE=Path(__file__).resolve().parents[1]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--policy',type=Path,required=True);ap.add_argument('--prefix',default='six_country');ap.add_argument('--data',type=Path,default=BASE/'data');ap.add_argument('--reference',type=Path,default=BASE/'reference');ap.add_argument('--output',type=Path,required=True);ap.add_argument('--allow-extra-authority',action='store_true');a=ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp);joint=root/'joint_information';joint.mkdir()
        for suffix in ['annual','bilateral','uses']:
            shutil.copy2(a.policy/(a.prefix+'_'+suffix+'.csv.gz'),joint/('joint_'+suffix+'.csv.gz'))
        shutil.copy2(a.reference/'account_cuts.csv.gz',joint/'account_cuts.csv.gz');shutil.copy2(a.reference/'integer_thresholds.csv',root/'integer_thresholds.csv')
        cmd=[sys.executable,str(BASE/'code/independent_audit.py'),'--source',str(a.data),'--results',str(root),'--out',str(a.output)]
        if a.allow_extra_authority:cmd.append('--allow-extra-authority')
        subprocess.run(cmd,check=True)
if __name__=='__main__':main()
