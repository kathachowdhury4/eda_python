"""Run disjoint quick-family campaign separately from the heavy cut job.
Never writes into another active campaign's evidence directory."""
import sys
from pathlib import Path
import campaign_upgrade048 as c
c.OUT=Path('reports/upgrade048_parallel/campaign')
if __name__=='__main__':c.main()
