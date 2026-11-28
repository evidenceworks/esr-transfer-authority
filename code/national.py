from pathlib import Path
import pandas as pd
d=Path(__file__).resolve().parents[1]/'data'
source=pd.read_csv(d/'IE_selected_source_cells.csv',float_precision='round_trip')
rows=[]
for s in ['WEM','WAM']:
    for record in source[source.scenario==s].sort_values('year').itertuples():
        rows.append(('Ireland',s,record.year,record.value_kt/1000,f'{record.sheet} R{record.row}; kt / 1000'))
for s,vals in [('WEM',[17.36311,16.57114]),('WAM',[16.48317,14.21221])]:
    rows.extend([('Croatia',s,y,v,'2025 national GHG projections Table 2-3; kt / 1000') for y,v in zip([2025,2030],vals)])
import sys
table=pd.DataFrame(rows,columns=['country','scenario','year','Mt','locator'])
pd.testing.assert_frame_equal(table,pd.read_csv(d/'national_transcription.csv'),check_exact=False,rtol=1e-13)
if len(sys.argv)>1: table.to_csv(Path(sys.argv[1])/'EPA_HR_source_replay.csv',index=False)
