"""A stage snapshot reuses a verified completed prefix and preserves the source."""
import argparse
import json
from pathlib import Path
import random

import pytest

from mitoweaver import checkpoint as C, evidence
from mitoweaver.run import Run, _file
from test_read_identity import native_builder


@pytest.fixture
def checkpoint_case(tmp_path):
    old = tmp_path/'original/mitoweaver'; old.mkdir(parents=True)
    raw = tmp_path/'original/reads.fq'; raw.write_text('@r\nACGT\n+\nIIII\n')
    nuclear = tmp_path/'original/asm/sample.asm.fa'; nuclear.parent.mkdir()
    nuclear.write_text('>n\nACGT\n')
    paths = [old/'work/candidates.fa']
    paths += [old/'work/source'/f for f in C.SOURCE_FILES]
    paths += [old/'work/build'/f for f in C.BUILD_FILES]
    paths += [old/'work/build_all'/f for f in C.BUILD_FILES[:5]]
    paths += [old/'work/bubble_audit'/f for f in evidence.BUBBLE_AUDIT_FILES]
    paths += [old/'evidence'/f for f in evidence.FILES]
    paths += [old/'evidence/bubbles'/f for f in (*evidence.BUBBLE_AUDIT_FILES,'raw_events.tsv','raw_carries.tsv')]
    paths += [old/'evidence/manifest.json',old/'work/oatk/sample.mito.ctg.fasta',old/'work/oatk/sample.pltd.ctg.fasta']
    for p in paths:
        p.parent.mkdir(parents=True, exist_ok=True); p.write_text('fixture '+p.name+'\n')
    stages = {s:dict(status='done',key=json.dumps({'input':str(old/'work/candidates.fa')},sort_keys=True),result={})
              for s in C.PREFIX_STAGES}
    stages['oatk']['result'] = dict(mt=str(paths[-2]),pt=str(paths[-1]),report=dict(
        primary_mt=str(paths[-2]),primary_pt=str(paths[-1]),attempts=[dict(prefix=str(old/'work/oatk/sample'))]))
    stages['source']['result'] = dict(mt_reference=str(paths[-2]))
    stages['evidence'] = dict(status='running',key='{}')
    params = dict(read_type='hifi',k=51,oatk_lineage='angiosperm',nuclear_depth=None,circuits=True,graph_min_kb=300.)
    doc=dict(sample='sample',inputs=dict(raw=_file(str(raw)),nuclear=_file(str(nuclear))),stages=stages,parameters=params)
    (old/'mitoweaver.json').write_text(json.dumps(doc))
    return dict(old=old,raw=raw,nuclear=nuclear,new=tmp_path/'fork',doc=doc)


def prepare(case):
    return C.prepare(case['old'],case['new'],case['raw'],case['nuclear'],'sample',min_free_bytes=0)


def args_for(receipt):
    return argparse.Namespace(out=receipt['output'],raw=receipt['raw'],nuclear=receipt['nuclear'],sample='sample',
        read_type='hifi',k=51,oatk_lineage='angiosperm',nuclear_depth=None,no_circuits=False,graph_min_kb=300.,
        mt=None,pt=None,reads=None)


def test_snapshot_preserves_bytes_and_relocates_keys(checkpoint_case):
    case=checkpoint_case
    original=(case['old']/'mitoweaver.json').read_bytes()
    r=prepare(case)
    prefix,_=C.verify(case['new']/'resume_checkpoint.json',args_for(r))
    assert (case['old']/'mitoweaver.json').read_bytes()==original
    assert (case['new']/'resume_original/mitoweaver.json').read_bytes()==original
    assert str(case['new']) in json.loads(prefix['source']['key'])['input']
    assert str(case['old']) not in prefix['source']['key']
    # Original wrapper cleanup cannot remove the preserved raw inode.
    case['raw'].unlink()
    assert Path(r['raw']).read_text().startswith('@r')
    C.verify(case['new']/'resume_checkpoint.json',args_for(r))


def test_changed_scientific_parameters_rejected(checkpoint_case):
    r=prepare(checkpoint_case); args=args_for(r); args.k=101
    with pytest.raises(ValueError,match='parameters changed'):
        C.verify(checkpoint_case['new']/'resume_checkpoint.json',args)


def test_changed_snapshot_bytes_rejected(checkpoint_case):
    r=prepare(checkpoint_case)
    p=checkpoint_case['new']/'work/candidates.fa'
    data=p.read_bytes(); p.write_bytes(b'X'+data[1:])
    with pytest.raises(ValueError,match='checksum changed'):
        C.verify(checkpoint_case['new']/'resume_checkpoint.json',args_for(r))


def test_running_prefix_not_forged_done(checkpoint_case):
    case=checkpoint_case; case['doc']['stages']['source']['status']='running'
    (case['old']/'mitoweaver.json').write_text(json.dumps(case['doc']))
    with pytest.raises(ValueError,match='complete evidence-stage prefix'):
        prepare(case)
    assert not case['new'].exists()


def test_code_key_mismatch_cannot_rerun_or_reuse_snapshot(tmp_path):
    r=Run(str(tmp_path)+'/',{})
    r.resume_prefix={'source':dict(status='done',key=json.dumps({'code':'old'},sort_keys=True),result={})}
    with pytest.raises(ValueError,match='cache key changed'):
        r.stage('source',lambda:pytest.fail('must not execute'),key={'code':'new'},cached=True)


def test_verified_prefix_reused_without_running_function(tmp_path):
    r=Run(str(tmp_path)+'/',{})
    r.resume_prefix={'oatk':dict(status='done',key='{}',result={'ok':True})}
    assert r.stage('oatk',lambda:pytest.fail('must not rerun'),key={})=={'ok':True}
    assert r.doc['stages']['oatk']['checkpoint']


def test_completed_native_build_reused_and_tampering_rejected(native_builder,tmp_path,monkeypatch):
    reads=tmp_path/'reads.fa'
    seq=''.join(random.Random(108).choices('ACGT',k=1800))
    reads.write_text(''.join(f'>r{i}\n{seq}\n' for i in range(100)))
    out=tmp_path/'build'
    assert C.completed_build(reads,out,str(native_builder),21,2)=='completed'
    monkeypatch.setattr(C.subprocess,'run',lambda *a,**kw:pytest.fail('completed build must be reused'))
    assert C.completed_build(reads,out,str(native_builder),21,8)=='reused'
    p=out/'lossless/read_nodes.tsv'
    p.write_bytes(p.read_bytes()+b'changed\n')
    with pytest.raises(ValueError,match='output checksum changed'):
        C.completed_build(reads,out,str(native_builder),21,8)


@pytest.mark.parametrize('name', ['mt_reference_0.fa', 'extend1/reads.fa'])
def test_depth_replay_inputs_are_copied_and_verified(checkpoint_case, name):
    case = checkpoint_case
    rel = Path('work/source') / name
    original = case['old'] / rel
    original.parent.mkdir(exist_ok=True)
    original.write_text('>original\nACGT\n')
    receipt = prepare(case)
    snapshot = case['new'] / rel
    assert snapshot.read_bytes() == original.read_bytes()
    C.verify(case['new'] / 'resume_checkpoint.json', args_for(receipt))
    snapshot.write_text('>original\nATGT\n')
    with pytest.raises(ValueError, match='checksum changed'):
        C.verify(case['new'] / 'resume_checkpoint.json', args_for(receipt))
    assert snapshot.read_bytes() != original.read_bytes()
