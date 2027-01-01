import pytest

from pandas.util._exceptions import rewrite_exception


class TestRewriteException:
    def test_rewrites_first_occurrence_only(self):
        # GH#72949: later occurrences may echo user-provided values
        with pytest.raises(ValueError, match=r"^Bar\.method requires \.\.\., got Foo$"):
            with rewrite_exception("Foo", "Bar"):
                raise ValueError("Foo.method requires ..., got Foo")

    def test_quoted_occurrence_not_rewritten(self):
        # GH#72949: quoted occurrences are user-provided values
        with pytest.raises(TypeError, match=r"^data type 'Foo' not understood$"):
            with rewrite_exception("Foo", "Bar"):
                raise TypeError("data type 'Foo' not understood")

    def test_message_without_occurrence_untouched(self):
        with pytest.raises(ValueError, match=r"^something else went wrong$"):
            with rewrite_exception("Foo", "Bar"):
                raise ValueError("something else went wrong")

    def test_no_args_raised_untouched(self):
        try:
            with rewrite_exception("Foo", "Bar"):
                raise ValueError
        except ValueError as err:
            assert not err.args
