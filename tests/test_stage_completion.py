"""Regress the observed false success after a cube validation failure."""
import json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from fastfish.commands.shell import FishShell,stage_complete

class Completion(unittest.TestCase):
 def setUp(self):
  self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name);self.folder=self.root/'cube';self.folder.mkdir()
  self.write(self.folder/'summary.json',{'shape':[7,3,3]});self.write(self.folder/'recipe.json',dict(validate=True,params={}))
 def write(self,path,value):path.write_text(json.dumps(value))
 def status(self,state):self.write(self.root/'status.json',dict(state=state,stage='cube',output=str(self.folder)))
 def test_failed_validation_with_summary_is_not_complete(self):
  self.status('failed');self.assertFalse(stage_complete(self.root,self.folder))
 def test_missing_or_failed_validation_is_not_complete(self):
  self.status('complete');self.assertFalse(stage_complete(self.root,self.folder));self.write(self.folder/'validation.json',dict(passed=False));self.assertFalse(stage_complete(self.root,self.folder))
 def test_passed_validation_and_matching_status(self):
  self.status('complete');self.write(self.folder/'validation.json',dict(passed=True));self.assertTrue(stage_complete(self.root,self.folder,True))
 def test_stale_other_status_cannot_finish_current_wait(self):
  self.write(self.root/'status.json',dict(state='complete',output=str(self.root/'other')));self.write(self.folder/'validation.json',dict(passed=True));self.assertFalse(stage_complete(self.root,self.folder,True))
 def test_wait_raises_on_real_failure_shape(self):
  self.status('failed');self.write(self.root/'active_job.json',dict(pid=999999,stage='cube',recipe=str(self.folder/'recipe.json'),log='job.log'))
  shell=FishShell(viewer='none');shell._state=lambda:dict(root=str(self.root));shell._data=lambda:None;shell._finish_table=lambda:self.fail('Failed job must not finish its table')
  with patch('fastfish.commands.shell.owned_process',return_value=False),patch('fastfish.commands.shell.stage_path',return_value=self.folder):
   with self.assertRaisesRegex(RuntimeError,'did not pass validation'):shell.do_wait('')

if __name__=='__main__':unittest.main()
