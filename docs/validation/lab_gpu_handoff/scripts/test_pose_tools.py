"""Synthetic unit tests: these are not scientific predictions or validation results."""
import copy
import unittest
from collect_af3 import metrics
from prepare_af3 import build


def fixture():
    return dict(job_id='synthetic_test', identity_verified=True, target_review_status='ready',
                chemical_entity_id='synthetic_ethanol', source_target_unit_ids=['synthetic'],
                sequence_evidence=['synthetic fixture'], construct_rationale='synthetic fixture only',
                ligand_chain_id='B', receptor_chain_ids=['A'],
                af3={'sequences':[{'protein':{'id':'A','sequence':'ACDEFGHIK'}},
                                  {'ligand':{'id':'B','smiles':'CCO'}}]})


class Tests(unittest.TestCase):
    def test_identity_required(self):
        j=fixture();j['identity_verified']=False
        with self.assertRaises(ValueError): build(j,[1])

    def test_input_and_seed_preserved(self):
        j=fixture();original=copy.deepcopy(j)
        x=build(j,[11,22,33])
        self.assertEqual(x['sequences'],j['af3']['sequences'])
        self.assertEqual(x['modelSeeds'],[11,22,33])
        self.assertEqual(j,original)

    def test_invalid_smiles_rejected(self):
        j=fixture();j['af3']['sequences'][1]['ligand']['smiles']='invalid('
        with self.assertRaises(ValueError): build(j,[1])

    def test_duplicate_chains_rejected(self):
        j=fixture();j['af3']['sequences'][1]['ligand']['id']='A'
        with self.assertRaises(ValueError): build(j,[1])

    def test_non_alphabetic_chain_order(self):
        s={'chain_ids':['B','A'],'chain_pair_iptm':[[.9,.2],[.3,.8]],
           'chain_pair_pae_min':[[0,5],[7,0]]}
        f={'atom_chain_ids':['A','B','B'],'atom_plddts':[90,40,60],
           'token_chain_ids':['B','A'],'pae':[[0,5],[7,0]]}
        x=metrics(s,f,'B',['A'])
        self.assertEqual(x['ligand_mean_plddt'],50)
        self.assertEqual(x['receptor_to_ligand_mean_pae'],7)
        self.assertEqual(x['ligand_to_receptor_mean_pae'],5)
        import json
        self.assertEqual(json.loads(x['interface_confidences_json'])['A']['chain_pair_iptm_receptor_to_ligand'],.3)

    def test_missing_interface_rejected(self):
        with self.assertRaises(ValueError): metrics({'chain_ids':['X','Y']},{},'B',['A'])

    def test_no_confidence_fabrication(self):
        x=metrics({'chain_ids':['A','B']},{},'B',['A'])
        self.assertIsNone(x['ligand_mean_plddt'])
        self.assertIsNone(x['receptor_to_ligand_mean_pae'])


if __name__ == '__main__': unittest.main()
