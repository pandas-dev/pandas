from email.message import Message
import io
from urllib.error import HTTPError

import pytest

import pandas._testing as tm


def test_raises_http_error_closes_the_error():
    body = io.BytesIO()
    with tm.raises_http_error(match="HTTP Error 404"):
        raise HTTPError("http://example.com", 404, "Not Found", Message(), body)
    assert body.closed


def test_raises_http_error_closes_the_error_on_a_mismatched_message():
    body = io.BytesIO()
    error = HTTPError("http://example.com", 500, "Server Error", Message(), body)
    with pytest.raises(AssertionError, match="Regex pattern did not match"):
        with tm.raises_http_error(match="HTTP Error 404"):
            raise error
    assert body.closed


def test_raises_http_error_reports_that_nothing_was_raised():
    with pytest.raises(pytest.fail.Exception, match="DID NOT RAISE"):
        with tm.raises_http_error(match="HTTP Error 404"):
            pass
