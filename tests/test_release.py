import unittest
from unittest.mock import patch
from tect_fluids import release

class ReleaseTests(unittest.TestCase):
    def test_installed_metadata_and_assets(self):
        r=release.installed()
        self.assertTrue(r["version_consistent"])
        self.assertTrue(r["candidate_version"])
        self.assertEqual(set(r["assets"]),set(release.ASSETS))
        self.assertTrue(all(len(v)==64 for v in r["assets"].values()))

    def test_qualification_is_not_publication_or_scientific_approval(self):
        env={"version_consistent":True,"candidate_version":True,"reference_dependency_profile":True}
        inspection={"schema_version":11,"cases":[{}]*18,"remetheon_revision":release.study.UPSTREAM,
                    "researchos_revision":release.study.CORE_REVISION,"recorded_replay_matches":True}
        audit={"no_reported_software_failures":True,"all_selected_metrics_match":True,"metrics":[{}]*47}
        ensemble={"fingerprints_match":True,"serial_replay_matches":True}
        numerical={"software_checks_passed":True,"checks":{k:True for k in ("report_values_match","report_bytes_match","final_field_bytes_match","config_matches","solver_checks_passed")}}
        with patch.object(release,"installed",return_value=env), patch.object(release,"inspect_bundle",return_value=inspection), patch.object(release.campaign,"audit",return_value=audit), patch.object(release.study,"verify",return_value=True), patch.object(release.ensemble,"verify",return_value=ensemble), patch.object(release.campaign,"read",return_value=b"fixture"), patch.object(release.campaign,"parse",return_value=numerical):
            result=release.qualify("study","ensemble","remetheon","core")
            self.assertTrue(result["qualification_checks_passed"])
            for k in ("publication_approved","production_approved","empirical_validation","independent_reproduction","new_parallel_replay_performed"):
                self.assertFalse(result[k])
            audit["all_selected_metrics_match"]=False
            self.assertFalse(release.qualify("study","ensemble","remetheon","core")["qualification_checks_passed"])
