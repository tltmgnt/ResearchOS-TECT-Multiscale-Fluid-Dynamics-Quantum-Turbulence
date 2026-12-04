import json
from pathlib import Path
import threading
import unittest
from http.server import HTTPServer
from urllib.request import urlopen, Request
from urllib.error import HTTPError
from tect_fluids.workspace import catalog, analyze_request, handler, CASES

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
    def test_http(self):
        with urlopen(self.url+"/") as r:
            self.assertIn(b"Multiscale Fluid Lab",r.read())
            self.assertIn("frame-ancestors",r.headers["Content-Security-Policy"])
        for path in ("/app.js","/style.css","/api/cases"):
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
    def test_measurement(self):
        r=analyze_request({"case":"measurement","measurement":self.fixtures["measurement"]},self.fixtures)
        self.assertEqual(r["software_status"],"NOT_ASSESSED")
        with self.assertRaises(ValueError):analyze_request({"case":"quantum","measurement":{}},self.fixtures)
