"""Regress the observed false success after a cube validation failure."""
import json,tempfile,unittest
from pathlib import Path
from unittest.mock import Mock, patch
from fastfish.commands.shell import FishShell
from fastfish.processing.jobs import job_snapshot, stage_complete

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
  with patch('fastfish.commands.shell.job_running',return_value=False),patch('fastfish.commands.shell.job_output',return_value=self.folder):
   with self.assertRaisesRegex(RuntimeError,'did not pass validation'):shell.do_wait('')

 def test_snapshot_checks_running_worker_and_current_validation(self):
  job = {'pid': 123, 'stage': 'cube', 'log': 'job.log'}
  process = Mock(pid=123)
  process.poll.return_value = None
  self.status('running')
  self.assertTrue(job_snapshot(self.root, job, self.folder, process)['running'])
  process.poll.return_value = 0
  self.status('complete')
  self.assertFalse(job_snapshot(self.root, job, self.folder, process)['complete'])
  self.write(self.folder/'validation.json', {'passed': True})
  snapshot = job_snapshot(self.root, job, self.folder, process)
  self.assertTrue(snapshot['complete'])
  self.assertEqual(snapshot['validation'], {'passed': True})

if __name__=='__main__':unittest.main()
