import json
import http.client
from pathlib import Path
import threading
import unittest
from http.server import HTTPServer
from urllib.request import urlopen, Request
from urllib.error import HTTPError
from tect_fluids.workspace import catalog, analyze_request, handler, CASES
from tect_fluids.spatial import analyze
from tect_fluids.cli import digest, json_bytes
import tempfile
import numpy as np
from tect_fluids.evidence_view import inspect_bundle

ROOT=Path(__file__).resolve().parents[1]/"examples"

class WorkspaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixtures=catalog(ROOT)
        cls.server=HTTPServer(("127.0.0.1",0),handler(cls.fixtures))
        cls.url="http://127.0.0.1:"+str(cls.server.server_port)
        cls.thread=threading.Thread(target=cls.server.serve_forever,daemon=True);cls.thread.start()
    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown();cls.thread.join();cls.server.server_close()
    def test_cases(self):
        for key in CASES:
            with self.subTest(key=key):
                r=analyze_request({"case":key},self.fixtures)
                self.assertNotEqual(r["software_status"],"FAIL")
                self.assertFalse(r["empirical_validation"])
                self.assertEqual(r["claim_state"],"UNVERIFIED")
                self.assertTrue(r["charts"])
                self.assertEqual(len(r["report_sha256"]),64)
                if key in ("navier_stokes3d","adaptive"):
                    preview=r["visualization"]
                    self.assertEqual(r["visualization_sha256"],digest(json_bytes(preview)))
                    self.assertEqual(r["report_sha256"],digest(json_bytes(r["report"])))
                    self.assertLessEqual(len(preview["frames"]),9)
                    self.assertAlmostEqual(preview["frames"][-1]["time"],r["report"]["snapshots"][-1]["time"])
                elif key=="filaments":
                    self.assertTrue(r["report"]["snapshots"][0]["filaments"])
    def test_http(self):
        with urlopen(self.url+"/") as r:
            self.assertIn(b"Multiscale Fluid Lab",r.read())
            self.assertIn("frame-ancestors",r.headers["Content-Security-Policy"])
        for path in ("/app.js","/volume.js","/style.css","/api/cases","/api/evidence"):
            with urlopen(self.url+path) as r:self.assertEqual(r.status,200)
        req=Request(self.url+"/api/analyze",data=b'{"case":"classical"}',headers={"Origin":self.url,"Content-Type":"application/json"})
        with urlopen(req) as r:self.assertEqual(json.load(r)["software_status"],"PASS")
    def test_rejection(self):
        for body,origin,code in ((b'{"case":"unknown"}',self.url,400),(b'{"case":"classical"}',"http://example.com",403),(b'{"case":"classical","case":"quantum"}',self.url,400)):
            req=Request(self.url+"/api/analyze",data=body,headers={"Origin":origin,"Content-Type":"application/json"})
            with self.assertRaises(HTTPError) as cm:urlopen(req)
            self.assertEqual(cm.exception.code,code)
        with self.assertRaises(HTTPError) as cm:urlopen(self.url+"/../README.md")
        self.assertEqual(cm.exception.code,404)
    def test_strict_request_headers(self):
        host="127.0.0.1:"+str(self.server.server_port)
        body=b'{"case":"classical"}'
        for extra,code in (([("Content-Type","application/json")],415), ([("Transfer-Encoding","identity")],415), ([("Expect","100-continue")],415), ([("Content-Length",str(len(body)))],415)):
            conn=http.client.HTTPConnection(host,timeout=5)
            conn.putrequest("POST","/api/analyze")
            conn.putheader("Origin",self.url)
            conn.putheader("Content-Type","application/json")
            conn.putheader("Content-Length",str(len(body)))
            for key,value in extra:conn.putheader(key,value)
            conn.endheaders(body)
            r=conn.getresponse();self.assertEqual(r.status,code)
            self.assertEqual(r.getheader("Connection"),"close")
            r.read();conn.close()
        with urlopen(self.url+"/") as r:
            self.assertNotIn("Python/",r.headers["Server"])
    def test_measurement(self):
        r=analyze_request({"case":"measurement","measurement":self.fixtures["measurement"]},self.fixtures)
        self.assertEqual(r["software_status"],"NOT_ASSESSED")
        with self.assertRaises(ValueError):analyze_request({"case":"quantum","measurement":{}},self.fixtures)

    def test_field_preview(self):
        r=analyze_request({"case":"spatial"},self.fixtures)
        field=r["report"]["field_preview"]
        self.assertEqual(field["shape"],[16,16,16])
        self.assertEqual(field["axis_order"],"xyz")
        for key in ("speed","vorticity","q"):
            self.assertEqual(len(field[key]),4096)
            self.assertTrue(np.isfinite(field[key]).all())
        self.assertNotIn("field_preview",analyze(self.fixtures["spatial"]))
        np.testing.assert_allclose(np.asarray(field["speed"]).reshape(16,16,16)[0,0,0],np.sqrt(3)*4/3)
        with urlopen(self.url+"/api/evidence") as res:
            self.assertEqual(json.load(res),{"available":False})

    def test_evidence_inspection(self):
        report={"empirical_validation":False}
        summary={"schema_version":6,"claim_state":"UNVERIFIED","empirical_validation":False,
                 "cases":{"demo":{"scope":"fixture","software_status":"PASS","empirical_validation":False,
                                  "report_sha256":digest(json_bytes(report))}}}
        tect={"replay_matches":True,"ledger":[{}],"report":{"state":{
            "claims":{"demo":{"state":"UNVERIFIED"}},
            "evidence":{"demo-reference":{"result":"UNCERTAIN","weight":0}}}}}
        raw={"inputs.json":json_bytes({}),"summary.json":json_bytes(summary),"reports.json":json_bytes({"demo":report}),
             "tect.json":json_bytes(tect),"review.html":b"fixture"}
        raw["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in raw.items()}})
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            for k,v in raw.items():(p/k).write_bytes(v)
            e=inspect_bundle(p)
            self.assertTrue(e["file_hashes_match"])
            self.assertTrue(e["case_hashes_match"])
            self.assertFalse(e["replay_performed"])
            self.assertFalse(e["source_authenticated"])
            self.assertEqual(e["cases"][0]["claim_state"],"UNVERIFIED")
            (p/"reports.json").write_text("{}")
            with self.assertRaises(ValueError):inspect_bundle(p)
