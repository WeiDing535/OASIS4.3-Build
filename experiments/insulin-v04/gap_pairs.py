"""List adjacent registered fragments that bound an internal gap."""
import json
from pathlib import Path

def pairs(rows):
    for record in sorted({r['sequence_record'] for r in rows}):
        ids=sorted((i for i,r in enumerate(rows) if r['sequence_record']==record),key=lambda i:rows[i]['start'])
        for i,j in zip(ids,ids[1:]):
            if rows[i]['end']+1>=rows[j]['start']:
                raise ValueError('Expected separated fragments after merging adjacent anchors')
            yield i,j

if __name__=='__main__':
    for pair in pairs(json.loads(Path('assigned/assignment.json').read_text())):
        print(*pair)
