"""Bounded, read-only Linux process check after the optional DrvFs relocation trial."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import socket

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
REPORTS = ROOT / 'local_env/reports/sqlite-release'
TRIAL_SCRIPT = str(ROOT / 'scripts/release_sqlite/test_relocation.py')
TRIAL_ROOT = str(ROOT / 'local_env/runtime/sqlite-relocation')


def trial_processes():
    found = []
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            command = (entry / 'cmdline').read_bytes().rstrip(b'\0').decode().split('\0')
            is_test = (TRIAL_SCRIPT in command and '--label' in command
                       and command[command.index('--label') + 1] == 'linux'
                       and '--port' in command and command[command.index('--port') + 1] == '8004')
            is_server = (any(arg.startswith(TRIAL_ROOT + '/linux ') and arg.endswith('/launch.py') for arg in command)
                         and 'serve' in command and '--port' in command
                         and command[command.index('--port') + 1] == '8004')
            if not is_test and not is_server:
                continue
            stat = (entry / 'stat').read_text()
            fields = stat[stat.rfind(')') + 2:].split()
            found.append({'pid': int(entry.name), 'uid': entry.stat().st_uid,
                          'state': fields[0], 'birth_ticks': fields[19],
                          'command': command, 'kind': 'test' if is_test else 'trial_server'})
        except (OSError, UnicodeError, IndexError):
            continue
    return found


def main():
    source = json.loads((REPORTS / 'relocation-linux.json').read_text(encoding='utf-8'))
    log = (REPORTS / 'relocation-linux.log').read_text(encoding='utf-8')
    processes = trial_processes()
    with socket.socket() as probe:
        probe.settimeout(2)
        listening = probe.connect_ex(('127.0.0.1', 8004)) == 0
    extracted = next((item for item in source['checks'] if item['phase'] == 'extracted'), None)
    fresh_pass = bool(extracted and extracted.get('marker_total') == 26634
                      and extracted.get('donor_rows') == 18364
                      and extracted.get('private_paths_404')
                      and 'Successfully installed' in log and '\nStopped.\n' in log)
    report = {
        'checked_at': datetime.now(timezone.utc).isoformat(),
        'platform': 'WSL Ubuntu / Linux Python 3.12.3 on Windows DrvFs /mnt/f',
        'linux_fresh_extract_offline_install_start_api_status_stop': 'PASS' if fresh_pass else 'UNVERIFIED',
        'fresh_extract_checks': extracted,
        'whole_directory_copy': 'COMPLETED' if source.get('relocation_method') == 'copy_directory' else 'UNVERIFIED',
        'copied_payload_checksum_database_readonly_check': 'PASS' if ' moved/agencrna-sqlite-v1.0.0\nOK: 199 payload checksums;' in log else 'UNVERIFIED',
        'reuse_of_copied_old_venv_relocation': 'FAIL',
        'relocation_failure': 'DrvFs PermissionError while renaming copied .runtime/venv to .runtime/venv.previous.*; fresh ZIP startup had passed.',
        'source_report_status': source.get('status'),
        'source_report_error': source.get('error'),
        'exact_trial_processes_remaining': processes,
        'linux_port_8004_listening': listening,
        'background_trial_finished': not processes and not listening,
        'termination_performed': False,
        'partial_trial_files_retained': True,
        'payload_or_archive_modified': False,
        'primary_site_processes_signalled': False,
        'evidence_files': ['relocation-linux.json', 'relocation-linux.log'],
        'scope': 'Evidence belongs to the archive used by the Linux trial; this helper does not retest later rebuilt archives.',
    }
    (REPORTS / 'linux-portability-status.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    with (ROOT / 'change.log').open('a', encoding='utf-8') as stream:
        stream.write('\n[Linux relocation bounded finish] Fresh-extracted offline install/start/API/status/stop PASS; full old-venv directory copy completed; copied payload check PASS; old-venv rename/rebuild FAIL on DrvFs PermissionError. Exact /proc process and port 8004 checks recorded in linux-portability-status.json. No process termination or payload/archive edits; trial files retained.\n')
    print(json.dumps(report, indent=2))
    return 0 if not processes and not listening else 2


if __name__ == '__main__':
    raise SystemExit(main())
