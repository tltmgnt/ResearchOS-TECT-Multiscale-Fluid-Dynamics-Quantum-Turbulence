import copy
import unittest
from tect_fluids import campaign

class CampaignTests(unittest.TestCase):
    def baseline(self):
        return {"baseline_manifest_sha256":"a"*64,"metrics":[
            {"id":"classical/energy","kind":"analytic_reference","expected":.25,"limit":1e-8},
            {"id":"classical/budget","kind":"reported_balance","expected":0.,"limit":1e-6}]}

    def submission(self):
        return {"schema_version":1,"protocol":campaign.PROTOCOL,"baseline_manifest_sha256":"a"*64,
                "reviewer_id":"synthetic test reviewer","implementation_sha256":"b"*64,
                "environment":"test only","method":"fabricated intake fixture",
                "metrics":{"classical/energy":.25},
                "review_items":{k:{"disposition":"NOT_ASSESSED","rationale":"test fixture",
                                    "artifact_sha256":None} for k in campaign.REVIEW_ITEMS}}

    def test_review_intake_never_validates(self):
        a=self.baseline();s=self.submission()
        self.assertEqual(len(campaign.protocol(a)["metric_requirements"]),1)
        r=campaign.intake(a,s)
        self.assertTrue(r["all_submitted_metrics_match"])
        for key in ("identity_authenticated","independence_authenticated","artifact_bytes_verified",
                    "independent_reproduction","empirical_validation"):
            self.assertFalse(r[key])
        self.assertEqual(r["claim_state"],"UNVERIFIED")
        self.assertEqual(r["review_status"],"HUMAN_REVIEW_REQUIRED")
        s["metrics"]["classical/energy"]=.3
        self.assertFalse(campaign.intake(a,s)["all_submitted_metrics_match"])

    def test_reject_wrong_baseline_and_incomplete_review(self):
        a=self.baseline()
        for key,value in (("baseline_manifest_sha256","c"*64),("metrics",{}),("review_items",{}),
                          ("implementation_sha256","not-a-hash")):
            s=self.submission();s[key]=value
            with self.assertRaises(ValueError):campaign.intake(a,s)
        s=self.submission()
        s["review_items"]["independent_implementation"]["disposition"]="SUPPORTED"
        with self.assertRaises(ValueError):campaign.intake(a,s)
        s["review_items"]["independent_implementation"]["artifact_sha256"]="d"*64
        self.assertFalse(campaign.intake(a,s)["artifact_bytes_verified"])

    def test_reject_nonfinite_and_extra_metrics(self):
        a=self.baseline();s=self.submission()
        s["metrics"]["classical/energy"]=float("inf")
        with self.assertRaises(ValueError):campaign.intake(a,s)
        s=self.submission();s["metrics"]["classical/budget"]=0
        with self.assertRaises(ValueError):campaign.intake(a,s)
