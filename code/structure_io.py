"""Load the open-format structural record in memory; original reflection payloads are excluded."""
from pathlib import Path
import json,gemmi

def read_block(path):
    path=Path(path)
    data=json.loads((path.parent/'models'/(path.stem+'.json')).read_text())
    doc=gemmi.cif.Document(); block=doc.add_new_block(data['block'])
    for tag,value in data['pairs']:block.set_pair(tag,value)
    for record in data['loops']:
        tags,values=record['tags'],record['values']; n=len(tags)
        loop=block.init_loop('',tags);loop.set_all_values([values[j::n] for j in range(n)])
    return doc
