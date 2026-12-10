"""Restart only the identity-verified, workspace-owned Django process."""
import json
import subprocess
import environment as env

env.database_info()
if env.WEB_STATE.exists():
    state = json.loads(env.WEB_STATE.read_text(encoding='utf-8'))
    if state['birth'] is None or env.process_birth(state['pid']) != state['birth']:
        raise RuntimeError('Django process identity cannot be verified; refusing to stop it.')
    subprocess.run(['taskkill', '/PID', str(state['pid']), '/T', '/F'], check=True)
    env.WEB_STATE.unlink()
    env.audit(f"Restart web only: stopped owned Django PID {state['pid']} after identity check; MySQL left running.")
env.manage('check')
env.start_web()
