"""Isolated inference using original scvi-tools 0.19.0 source classes.

No installed scvi import, training stack, or monkey patch. Uses current PyTorch;
this is a historical inference-implementation comparison, not a full old environment.
"""
import ast
import collections
import hashlib
import json
from pathlib import Path
import pickle
import sys
import types
from typing import Callable, Iterable, List, Literal, Optional
import zipfile

from windows_runtime import configure_conda_dlls
configure_conda_dlls()
import numpy as np
import pandas as pd
from scipy import sparse
import torch
from torch import nn
from torch.distributions import Normal
from torch.nn import ModuleList


def definitions(source, names, namespace):
    tree = ast.parse(source)
    selected = [node for node in tree.body if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in names]
    for node in selected:
        node.decorator_list = []  # CPU device-movement wrapper only
    exec(compile(ast.Module(body=selected, type_ignores=[]), '<scvi-0.19.0-original-source>', 'exec'), namespace)


def main():
    work, wheel, checkpoint_path = map(Path, sys.argv[1:])
    torch.set_num_threads(2)
    ns = dict(globals())
    with zipfile.ZipFile(wheel) as z:
        sources = {name: z.read(name).decode() for name in [
            'scvi/nn/_utils.py', 'scvi/nn/_base_components.py',
            'scvi/module/_classifier.py', 'scvi/module/_scanvae.py']}
    definitions(sources['scvi/nn/_utils.py'], {'one_hot'}, ns)
    definitions(sources['scvi/nn/_base_components.py'], {'_identity', 'FCLayers', 'Encoder'}, ns)
    definitions(sources['scvi/module/_classifier.py'], {'Classifier'}, ns)
    tree = ast.parse(sources['scvi/module/_scanvae.py'])
    cls = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'SCANVAE')
    classify = next(n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == 'classify')
    classify.decorator_list = []
    exec(compile(ast.Module(body=[classify], type_ignores=[]), '<original-0.19-classify>', 'exec'), ns)

    class IndexCompat(pickle.Unpickler):
        def find_class(self, module, name):
            if module == 'pandas.core.indexes.numeric' and name in {'NumericIndex','Int64Index','UInt64Index','Float64Index'}:
                return pd.Index
            return super().find_class(module,name)
    reader = types.ModuleType('pandas_compat');reader.Unpickler=IndexCompat;reader.load=pickle.load
    ck = torch.load(checkpoint_path,map_location='cpu',weights_only=False,pickle_module=reader)
    params = ck['attr_dict']['init_params_']
    direct = params['non_kwargs']; kw = params['kwargs']['model_kwargs']
    registry = ck['attr_dict']['registry_']
    batches = registry['field_registries']['batch']['state_registry']['categorical_mapping']
    labels = registry['field_registries']['labels']['state_registry']['categorical_mapping']
    labels = [v for v in labels if v != 'Unknown']
    encoder = ns['Encoder'](
        len(ck['var_names']), direct['n_latent'], n_cat_list=[len(batches)],
        n_layers=direct['n_layers'],n_hidden=direct['n_hidden'],dropout_rate=direct['dropout_rate'],
        distribution=kw['latent_distribution'], inject_covariates=kw['deeply_inject_covariates'],
        use_batch_norm=False,use_layer_norm=True,return_dist=True)
    classifier = ns['Classifier'](
        direct['n_latent'],n_labels=len(labels),n_layers=direct['n_layers'],
        n_hidden=direct['n_hidden'],dropout_rate=direct['dropout_rate'],use_batch_norm=False,use_layer_norm=True)
    for prefix, component in [('z_encoder.',encoder),('classifier.',classifier)]:
        state = {k[len(prefix):]:v for k,v in ck['model_state_dict'].items() if k.startswith(prefix)}
        component.load_state_dict(state,strict=True)
        component.eval()
    legacy = types.SimpleNamespace(log_variational=True, encode_covariates=True,
                                  z_encoder=encoder, classifier=classifier,use_labels_groups=False)
    x = sparse.load_npz(work/'counts.npz')
    metadata = json.loads((work/'panel.json').read_text())
    batch_codes = pd.Categorical(metadata['genotype'],categories=batches).codes
    probabilities,latent = [],[]
    with torch.inference_mode():
        for start in range(0,x.shape[0],128):
            xx = torch.tensor(x[start:start+128].toarray())
            bb = torch.tensor(batch_codes[start:start+128,None],dtype=torch.int64)
            probabilities.append(ns['classify'](legacy,xx,batch_index=bb).numpy())
            qz,_ = encoder(torch.log(1+xx),bb)
            latent.append(qz.loc.numpy())
    np.savez(work/'legacy_outputs.npz',probabilities=np.concatenate(probabilities),latent=np.concatenate(latent))
    (work/'legacy_scope.json').write_text(json.dumps({
        'scvi_installed_imported': 'scvi' in sys.modules,
        'historical_source_version':'0.19.0', 'torch_version':torch.__version__,
        'scope':'Original FCLayers, Encoder, Classifier and SCANVAE.classify from official wheel; current PyTorch, not a complete historical environment',
        'source_sha256':{k:hashlib.sha256(v.encode()).hexdigest() for k,v in sources.items()},
        'wheel_sha256':hashlib.sha256(wheel.read_bytes()).hexdigest(),
        'labels':labels,
    },indent=2))


if __name__ == '__main__':
    main()
