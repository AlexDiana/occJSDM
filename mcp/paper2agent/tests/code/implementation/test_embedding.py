"""Breaks caught: embedding columns fitted under the default prior, embedding R-hat counted as a
convergence failure, package checks lost or altered, and bad embedding input accepted."""
import asyncio
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import uuid
import pytest
from fastmcp import Client

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/'src'))
# Overridable so that these tests also run on a host whose runtime is elsewhere.
RSCRIPT = os.environ.get('P2A_TEST_RSCRIPT','/usr/local/bin/Rscript')
R_PROJECT = os.environ.get('P2A_TEST_R_PROJECT',str(ROOT/'r-runtime'))
MCMC = dict(nchain=2,nburn=30,niter=30,nthin=1)

@pytest.fixture(autouse=True)
def root_env(monkeypatch):
    monkeypatch.setenv('P2A_PROJECT_ROOT',str(ROOT))
    monkeypatch.setenv('P2A_RSCRIPT',RSCRIPT)
    monkeypatch.setenv('P2A_R_PROJECT',R_PROJECT)

def native(script,*args):
    done = subprocess.run([RSCRIPT,'--vanilla',str(Path(__file__).with_name(script)),R_PROJECT,*map(str,args)],capture_output=True,text=True)
    assert done.returncode==0,done.stdout+done.stderr

@pytest.fixture(scope='module')
def inputs():
    folder = ROOT/'artifacts'/('test-embedding-'+uuid.uuid4().hex)
    folder.mkdir(parents=True)
    native('embedding_inputs.R',folder)
    yield folder,json.loads((folder/'meta.json').read_text())
    shutil.rmtree(folder)

def call(name,**args):
    from tools.quickstart import quickstart_mcp
    async def go():
        async with Client(quickstart_mcp) as client:
            return (await client.call_tool(name,args)).data
    return asyncio.run(go())

def options(meta,embedding=True):
    names = meta['embedding'] if embedding else []
    params = dict(n_factors=1)
    if embedding:
        params['embeddingVars'] = names
    return dict(occCovariates=meta['measured']+names,collCovariates=meta['collection'],threshold=1,listParams=params,MCMCparams=MCMC)

def test_parallel_chains_give_the_same_embedding_fit(inputs):
    folder,meta = inputs; o = options(meta['binary']); fits = []
    for ncores in (1,2):
        o['MCMCparams'] = {**MCMC,'ncores':ncores}
        fits.append(path_of(call('fit_model',data_path=str(folder/'binary.rds'),options=o,seed=43),'fit'))
    done = subprocess.run([RSCRIPT,'--vanilla','-e','a <- commandArgs(TRUE); stopifnot(identical(readRDS(a[1])$results_output,readRDS(a[2])$results_output), readRDS(a[2])$infos$execution$ncores == 2)',*fits],capture_output=True,text=True)
    assert done.returncode==0,done.stderr

def test_timeout_leaves_no_parallel_worker(inputs,monkeypatch):
    folder,meta = inputs; o = options(meta['binary']); o['MCMCparams'] = dict(nchain=2,nburn=500000,niter=10,nthin=1,ncores=2)
    from tools import runtime
    pids = []; real = asyncio.create_subprocess_exec
    async def spy(*a,**k):
        process = await real(*a,**k); pids.append(process.pid); return process
    monkeypatch.setattr(runtime.asyncio,'create_subprocess_exec',spy)
    monkeypatch.setenv('P2A_TIMEOUT_SECONDS','12')
    with pytest.raises(Exception,match='exceeded'):
        call('fit_model',data_path=str(folder/'binary.rds'),options=o,seed=1)
    time.sleep(3)
    left = subprocess.run(['pgrep','-g',str(pids[0])],capture_output=True,text=True).stdout.split()
    assert left==[]

def path_of(result,kind):
    return next(a['path'] for a in result['artifacts'] if a['kind']==kind)

@pytest.mark.parametrize('model',['binary','two_stage'])
def test_embedding_fit_checks_and_share_match_the_package(inputs,model,tmp_path):
    folder,meta = inputs; m = meta[model]; o = options(m); data = folder/(model+'.rds')
    valid = call('validate_data',data_path=str(data),occCovariates=o['occCovariates'],collCovariates=o['collCovariates'],embeddingVars=m['embedding'])
    assert valid['eligible'] is True,valid['issues']
    assert valid['design']['embedding_columns']==m['embedding'] and valid['design']['measured_covariates']==m['measured']
    assert any('only for binary data' in n for n in valid['notes'])==(model!='binary')
    fit = call('fit_model',data_path=str(data),options=o,seed=41)
    assert fit['settings']['listParams']['embeddingVars']==m['embedding']
    assert any('experimental grouped prior' in q for q in fit['qualifications'])
    assert any('four chains' in q for q in fit['qualifications'])
    diag = call('diagnostics',fit_id=fit['fit_id'],max_rows=20)
    assert not any(r['param']=='beta_psi' and r['label1'] in m['embedding'] for r in diag['rows'])
    summary = call('summarise_fit',fit_id=fit['fit_id'],max_rows=2)
    assert summary['grouped_convergence']['verdict']==diag['grouped_convergence']['verdict']
    assert len(summary['embedding_share']['rows'])==2
    request = tmp_path/'request.json'
    request.write_text(json.dumps(dict(options=o,seed=41,data=str(data),fit=path_of(fit,'fit'),grouped=diag['grouped_convergence'],
        screening=diag['screening'],checks_csv=path_of(diag,'grouped_convergence'),share_csv=path_of(summary,'embedding_share'))))
    native('compare_embedding.R',request)

def test_fit_without_embedding_reports_no_embedding_results(inputs):
    folder,meta = inputs
    fit = call('fit_model',data_path=str(folder/'binary.rds'),options=options(meta['binary'],embedding=False),seed=41)
    diag = call('diagnostics',fit_id=fit['fit_id']); summary = call('summarise_fit',fit_id=fit['fit_id'])
    assert 'grouped_convergence' not in diag and 'embedding_rows_left_out' not in diag['screening']
    assert 'grouped_convergence' not in summary and 'embedding_share' not in summary
    assert not any('embedding' in q for q in fit['qualifications'])

@pytest.mark.parametrize('name,fragment',[('constant','must vary across sites'),('text','must be numeric'),('one_species','more than one species')])
def test_unusable_embedding_data_rejected_by_validation_and_fit(inputs,name,fragment):
    folder,meta = inputs; o = options(meta['binary']); data = str(folder/(name+'.rds'))
    valid = call('validate_data',data_path=data,occCovariates=o['occCovariates'],collCovariates=[],embeddingVars=meta['binary']['embedding'])
    assert valid['eligible'] is False and any(fragment in i for i in valid['issues']),valid['issues']
    with pytest.raises(Exception,match=fragment):
        call('fit_model',data_path=data,options=o,seed=41)

def test_embedding_columns_must_be_occupancy_covariates_and_unique(inputs):
    folder,meta = inputs; m = meta['binary']; data = str(folder/'binary.rds')
    valid = call('validate_data',data_path=data,occCovariates=m['measured'],collCovariates=[],embeddingVars=m['embedding'])
    assert valid['eligible'] is False and any('also be listed in occCovariates' in i for i in valid['issues'])
    with pytest.raises(Exception,match='unique'):
        call('validate_data',data_path=data,occCovariates=m['measured']+m['embedding'],collCovariates=[],embeddingVars=m['embedding'][:1]*2)
