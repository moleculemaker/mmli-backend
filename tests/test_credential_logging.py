"""Services must not write credentials or session tokens to the log."""
import logging

import requests

from services import minio_service, userinfo_service


def test_minio_client_setup_does_not_log_access_key(monkeypatch, caplog):
    # The access key is the MinIO root user name; it was logged in full on every start.
    monkeypatch.setattr(minio_service, "MINIO_ACCESS_KEY", "marker-root-user-4b7d")
    caplog.set_level(logging.DEBUG)

    minio_service.MinIOService()

    assert "Setting up MinIO client" in caplog.text
    assert "marker-root-user-4b7d" not in caplog.text


def test_failed_token_verification_does_not_log_token(monkeypatch, caplog):
    def fail(*args, **kwargs):
        raise requests.ConnectionError("userinfo endpoint unreachable")

    monkeypatch.setattr(userinfo_service.requests, "get", fail)
    caplog.set_level(logging.DEBUG)

    assert userinfo_service.userinfo("marker-session-token-8a2f") is None

    assert "OAuth2 token verification failed" in caplog.text
    assert "marker-session-token-8a2f" not in caplog.text
