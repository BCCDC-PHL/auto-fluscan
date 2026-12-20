"""
Run-complete notification emails, sent through the MCMS notification API.

Same transport and config as auto-cpo and the other BCCDC-PHL auto-* tools: an
OAuth2 client-credentials token from ``auth_url``, then a JSON POST of an HTML
email to ``email_url``. ``config.load_config`` merges the credentials from
``notification.system_config_file`` into ``config['notification']``.
"""

import collections
import json
import logging
import os
import uuid
from importlib.resources import files

import requests
from jinja2 import Environment
from requests.auth import HTTPBasicAuth

from auto_fluscan import parsers, post_analysis

REQUEST_TIMEOUT_SECONDS = 60


def _get_access_token(notification_config: dict):
    """Return an access token from the MCMS auth service, or None if authentication fails."""
    client_id = notification_config['client_id']
    response = requests.post(
        notification_config['auth_url'],
        data={"client_id": client_id, "grant_type": "client_credentials"},
        headers={"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded"},
        auth=HTTPBasicAuth(client_id, notification_config['client_secret']),
        timeout=REQUEST_TIMEOUT_SECONDS,
    )
    if response.status_code != 200:
        logging.error(json.dumps({
            "event_type": "email_authentication_failed",
            "status_code": response.status_code,
            "message": response.text,
        }))
        return None
    return response.json()['access_token']


def _prepare_email_body(email_data: dict, notification_config: dict) -> dict:
    """Render the HTML template and return the request body for the notification API."""
    template_text = files("auto_fluscan").joinpath("templates/run_complete_email.html").read_text()
    body = Environment(autoescape=True).from_string(template_text).render(email_data)
    return {
        "messageId": str(uuid.uuid4()),
        "from": notification_config['sender_email'],
        "email": {
            "to": notification_config['recipient_email_addresses'],
            "subject": f"[auto-fluscan] Analysis Complete: {email_data['run_id']} ({email_data['workflow']})",
            "bodyType": "html",
            "body": body,
        },
    }


def _collect_email_data(config: dict, run_id: str) -> dict:
    """Return the template data for a run: its rows from the status CSV, the segment order, and a count per status."""
    isolates = parsers.read_csv(post_analysis.status_csv_path(config, run_id))
    status_counts = collections.Counter(isolate['status'] for isolate in isolates)
    return {
        "run_id": run_id,
        "workflow": config['name'],
        "isolates": isolates,
        "segments": post_analysis.SEGMENTS,
        "status_counts": dict(sorted(status_counts.items())),
    }


def send_notification_email(config: dict, run_id: str) -> None:
    """
    Email the run's status summary to ``notification.recipient_email_addresses``.
    The rendered HTML is also written to ``<analysis_output_dir>/<run_id>/<run_id>_notification_email.html``.
    """
    notification_config = config['notification']
    email_body = _prepare_email_body(_collect_email_data(config, run_id), notification_config)

    html_path = os.path.join(config['analysis_output_dir'], run_id, f"{run_id}_notification_email.html")
    with open(html_path, 'w') as f:
        f.write(email_body['email']['body'] + '\n')

    access_token = _get_access_token(notification_config)
    if not access_token:
        return

    response = requests.post(
        notification_config['email_url'],
        json=email_body,
        headers={"Accept": "application/json", "Authorization": "Bearer " + access_token},
        timeout=REQUEST_TIMEOUT_SECONDS,
    )
    if not response.ok:
        logging.error(json.dumps({
            "event_type": "email_send_failed",
            "run_id": run_id,
            "status_code": response.status_code,
            "message": response.text,
        }))
        return
    logging.info(json.dumps({
        "event_type": "email_notification_sent",
        "run_id": run_id,
        "workflow": config['name'],
        "message_id": email_body['messageId'],
        "notification_email_path": html_path,
    }))
