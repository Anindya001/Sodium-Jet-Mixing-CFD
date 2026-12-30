"""Rebuild documentation tables from the archived, complete synthetic suite."""
import io,json
from contextlib import redirect_stdout
from pathlib import Path
from compare import compare,names
from reconstruction import report
data=json.loads(Path('docs/synthetic-results.json').read_text())
if set(data)!=set(names):raise ValueError('Incomplete study')
for key,row in data.items():
    if not row['steady_screen']:raise ValueError('Review steady screen: '+key)
    if row['central_probe_tags']!=row['probe_rows'][0]:raise ValueError('Incorrect central probe index')
output=io.StringIO()
with redirect_stdout(output):report(data)
path=Path('docs/verification.md')
before,after=path.read_text().split('<!-- TABLES START -->')
_,after=after.split('<!-- TABLES END -->')
path.write_text(before+'<!-- TABLES START -->\n\n'+compare(data)+'\n\n'+output.getvalue()+'\n<!-- TABLES END -->'+after)
