"""Amendment 7a: rebuild prompts_bicr6.jsonl with RDKit canonical aromatic SMILES. Only the 'Drug SMILES:' line changes.
Writes prompts_bicr6_rdkit.jsonl (new file, mode 'x'). Run with decoder_fix/rdkit_venv."""
import json, re, hashlib
from rdkit import Chem, rdBase
out = open('prompts_bicr6_rdkit.jsonl', 'x')
for l in open('prompts_bicr6.jsonl'):
    r = json.loads(l); old = re.search(r'Drug SMILES: (\S+)\n', r['prompt']).group(1)
    new = Chem.MolToSmiles(Chem.MolFromSmiles(old), isomericSmiles=True, canonical=True)
    p = r['prompt'].replace(f'Drug SMILES: {old}\n', f'Drug SMILES: {new}\n', 1)
    assert p.count('Drug SMILES:') == 1 and (new in p)
    r.update(prompt=p, prompt_sha=hashlib.sha256(p.encode()).hexdigest()[:16], smiles_format=f'rdkit_canonical_aromatic (RDKit {rdBase.rdkitVersion}, isomeric)',
             smiles_lincs_compoundinfo=old)
    out.write(json.dumps(r) + '\n')
out.close()
