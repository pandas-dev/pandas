from __future__ import annotations

from functools import wraps
import inspect
from textwrap import dedent
from typing import (
    TYPE_CHECKING,
    Any,
    cast,
)
import warnings

from pandas._libs.properties import cache_readonly
from pandas.util._exceptions import find_stack_level

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Mapping,
    )

    from pandas._typing import (
        F,
        P,
        T,
    )
    from pandas.errors import PandasChangeWarning


def deprecate(
    klass: type[Warning],
    name: str,
    alternative: Callable[P, T],
    version: str,
    alt_name: str | None = None,
    stacklevel: int = 2,
    msg: str | None = None,
) -> Callable[P, T]:
    """
    Return a new function that emits a deprecation warning on use.

    To use this method for a deprecated function, another function
    `alternative` with the same signature must exist. The deprecated
    function will emit a deprecation warning, and in the docstring
    it will contain the deprecation directive with the provided version
    so it can be detected for future removal.

    Parameters
    ----------
    klass : Warning
        The warning class to use.
    name : str
        Name of function to deprecate.
    alternative : func
        Function to use instead.
    version : str
        Version of pandas in which the method has been deprecated.
    alt_name : str, optional
        Name to use in preference of alternative.__name__.
    stacklevel : int, default 2
    msg : str
        The message to display in the warning.
        Default is '{name} is deprecated. Use {alt_name} instead.'
    """
    alt_name = alt_name or alternative.__name__  # ty: ignore[missing-attribute, unsound-assignment]
    warning_msg = msg or f"{name} is deprecated, use {alt_name} instead."

    @wraps(alternative)
    def wrapper(*args: P.args, **kwargs: P.kwargs) -> T:
        warnings.warn(warning_msg, klass, stacklevel=stacklevel)
        return alternative(*args, **kwargs)

    # adding deprecated directive to the docstring
    msg = msg or f"Use `{alt_name}` instead."
    doc_error_msg = (
        "deprecate needs a correctly formatted docstring in "
        "the target function (should have a one liner short "
        "summary, and opening quotes should be in their own "
        f"line). Found:\n{alternative.__doc__}"
    )

    # when python is running in optimized mode (i.e. `-OO`), docstrings are
    # removed, so we check that a docstring with correct formatting is used
    # but we allow empty docstrings
    if alternative.__doc__:  # ty: ignore[truthiness-test-of-none-union]
        if alternative.__doc__.count("\n") < 3:
            raise AssertionError(doc_error_msg)
        empty1, summary, empty2, doc_string = alternative.__doc__.split("\n", 3)
        if empty1 or (empty2 and not summary):
            raise AssertionError(doc_error_msg)
        wrapper.__doc__ = dedent(
            f"""
        {summary.strip()}

        .. deprecated:: {version}
            {msg}

        {dedent(doc_string)}"""
        )
    return wrapper


def deprecate_kwarg(
    klass: type[Warning],
    old_arg_name: str,
    new_arg_name: str | None,
    mapping: Mapping[Any, Any] | Callable[[Any], Any] | None = None,
    stacklevel: int = 2,
) -> Callable[[Callable[P, T]], Callable[P, T]]:
    """
    Decorator to deprecate a keyword argument of a function.

    Parameters
    ----------
    klass : Warning
        The warning class to use.
    old_arg_name : str
        Name of argument in function to deprecate.
    new_arg_name : str or None
        Name of preferred argument in function. Use None to raise warning that
        ``old_arg_name`` keyword is deprecated.
    mapping : dict or callable
        If mapping is present, use it to translate old arguments to
        new arguments. A callable must do its own value checking;
        values not found in a dict will be forwarded unchanged.
    stacklevel : int, default 2

    Examples
    --------
    The following deprecates 'cols', using 'columns' instead

    >>> @deprecate_kwarg(FutureWarning, old_arg_name="cols", new_arg_name="columns")
    ... def f(columns=""):
    ...     print(columns)
    >>> f(columns="should work ok")
    should work ok

    >>> f(cols="should raise warning")  # doctest: +SKIP
    FutureWarning: cols is deprecated, use columns instead
      warnings.warn(msg, FutureWarning)
    should raise warning

    >>> f(cols="should error", columns="can't pass do both")  # doctest: +SKIP
    TypeError: Can only specify 'cols' or 'columns', not both

    >>> @deprecate_kwarg(FutureWarning, "old", "new", {"yes": True, "no": False})
    ... def f(new=False):
    ...     print("yes!" if new else "no!")
    >>> f(old="yes")  # doctest: +SKIP
    FutureWarning: old='yes' is deprecated, use new=True instead
      warnings.warn(msg, FutureWarning)
    yes!

    To raise a warning that a keyword will be removed entirely in the future

    >>> @deprecate_kwarg(FutureWarning, old_arg_name="cols", new_arg_name=None)
    ... def f(cols="", another_param=""):
    ...     print(cols)
    >>> f(cols="should raise warning")  # doctest: +SKIP
    FutureWarning: the 'cols' keyword is deprecated and will be removed in a
    future version. Please take steps to stop the use of 'cols'
    should raise warning
    >>> f(another_param="should not raise warning")  # doctest: +SKIP
    should not raise warning

    >>> f(cols="should raise warning", another_param="")  # doctest: +SKIP
    FutureWarning: the 'cols' keyword is deprecated and will be removed in a
    future version. Please take steps to stop the use of 'cols'
    should raise warning
    """
    if mapping is not None and not hasattr(mapping, "get") and not callable(mapping):
        raise TypeError(
            "mapping from old to new argument values must be dict or callable!"
        )

    def _deprecate_kwarg(func: Callable[P, T]) -> Callable[P, T]:
        @wraps(func)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> T:
            __tracebackhide__ = True

            old_arg_value = kwargs.pop(old_arg_name, None)

            if old_arg_value is not None:
                if new_arg_name is None:
                    msg = (
                        f"the {old_arg_name!r} keyword is deprecated and "
                        "will be removed in a future version. Please take "
                        f"steps to stop the use of {old_arg_name!r}"
                    )
                    warnings.warn(msg, klass, stacklevel=stacklevel)
                    kwargs[old_arg_name] = old_arg_value  # ty: ignore[invalid-assignment]
                    return func(*args, **kwargs)

                elif mapping is not None:
                    if callable(mapping):
                        new_arg_value = mapping(old_arg_value)  # ty: ignore[call-to-function-with-unknown-signature]
                    else:
                        new_arg_value = mapping.get(old_arg_value, old_arg_value)
                    msg = (
                        f"the {old_arg_name}={old_arg_value!r} keyword is "
                        "deprecated, use "
                        f"{new_arg_name}={new_arg_value!r} instead."
                    )
                else:
                    new_arg_value = old_arg_value
                    msg = (
                        f"the {old_arg_name!r} keyword is deprecated, "
                        f"use {new_arg_name!r} instead."
                    )

                warnings.warn(msg, klass, stacklevel=stacklevel)
                if kwargs.get(new_arg_name) is not None:
                    msg = (
                        f"Can only specify {old_arg_name!r} "
                        f"or {new_arg_name!r}, not both."
                    )
                    raise TypeError(msg)
                kwargs[new_arg_name] = new_arg_value  # ty: ignore[invalid-assignment]
            return func(*args, **kwargs)

        return wrapper

    return _deprecate_kwarg


def _format_argument_list(allow_args: list[str]) -> str:
    """
    Convert the allow_args argument (either string or integer) of
    `deprecate_nonkeyword_arguments` function to a string describing
    it to be inserted into warning message.

    Parameters
    ----------
    allow_args : list, tuple or int
        The `allow_args` argument for `deprecate_nonkeyword_arguments`,
        but None value is not allowed.

    Returns
    -------
    str
        The substring describing the argument list in best way to be
        inserted to the warning message.

    Examples
    --------
    `format_argument_list([])` -> ''
    `format_argument_list(['a'])` -> "except for the arguments 'a'"
    `format_argument_list(['a', 'b'])` -> "except for the arguments 'a' and 'b'"
    `format_argument_list(['a', 'b', 'c'])` ->
        "except for the arguments 'a', 'b' and 'c'"
    """
    if "self" in allow_args:
        allow_args.remove("self")
    if not allow_args:
        return ""
    elif len(allow_args) == 1:
        return f" except for the argument '{allow_args[0]}'"
    else:
        last = allow_args[-1]
        args = ", ".join(["'" + x + "'" for x in allow_args[:-1]])
        return f" except for the arguments {args} and '{last}'"


def future_version_msg(version: str | None) -> str:
    """Specify which version of pandas the deprecation will take place in."""
    if version is None:
        return "In a future version of pandas"
    else:
        return f"Starting with pandas version {version}"


def deprecate_nonkeyword_arguments(
    klass: type[PandasChangeWarning],
    allowed_args: list[str] | None = None,
    name: str | None = None,
) -> Callable[[Callable[P, T]], Callable[P, T]]:
    """
    Decorator to deprecate a use of non-keyword arguments of a function.

    Parameters
    ----------
    klass : Warning
        The warning class to use.
    allowed_args : list, optional
        In case of list, it must be the list of names of some
        first arguments of the decorated functions that are
        OK to be given as positional arguments. In case of None value,
        defaults to list of all arguments not having the
        default value.
    name : str, optional
        Name to show in the warning message. Defaults to the function's
        ``__qualname__``, or ``__name__`` for methods. For methods, the
        class of ``self`` is always prepended.
    """

    def decorate(func: Callable[P, T]) -> Callable[P, T]:
        old_sig = inspect.signature(func)

        if allowed_args is not None:
            allow_args = allowed_args
        else:
            allow_args = [
                p.name
                for p in old_sig.parameters.values()
                if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
                and p.default is p.empty
            ]

        new_params = [
            p.replace(kind=p.KEYWORD_ONLY)
            if (
                p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
                and p.name not in allow_args
            )
            else p
            for p in old_sig.parameters.values()
        ]
        new_params.sort(key=lambda p: p.kind)
        new_sig = old_sig.replace(parameters=new_params)

        num_allow_args = len(allow_args)
        is_method = next(iter(old_sig.parameters), None) == "self"
        func_name = name or (func.__name__ if is_method else func.__qualname__)  # ty: ignore[missing-attribute]

        @wraps(func)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> T:
            if len(args) > num_allow_args:
                # name the class of self, not the defining class, GH#48650
                qualname = (
                    f"{type(args[0]).__name__}.{func_name}" if is_method else func_name
                )
                msg = (
                    f"{future_version_msg(klass.version())} all arguments of "
                    f"{qualname}{_format_argument_list(allow_args)} "
                    "will be keyword-only."
                )
                warnings.warn(
                    msg,
                    klass,
                    stacklevel=find_stack_level(),
                )
            return func(*args, **kwargs)

        # error: "Callable[P, T]" has no attribute "__signature__"
        wrapper.__signature__ = new_sig  # type: ignore[attr-defined]  # ty: ignore[missing-attribute]
        return wrapper

    return decorate


def deprecate_first_arg_keyword(
    klass: type[PandasChangeWarning], old_arg_name: str
) -> Callable[[Callable[P, T]], Callable[P, T]]:
    """
    Decorator to deprecate passing a renamed positional-only first argument
    by its old keyword name.

    The renamed argument must be the last positional-only parameter, so this
    works for both functions (``source, /``) and methods (``self, source, /``).

    Parameters
    ----------
    klass : Warning
        The warning class to use.
    old_arg_name : str
        The name the first argument had before it became positional-only.
    """

    def decorate(func: Callable[P, T]) -> Callable[P, T]:
        params = inspect.signature(func).parameters
        n_positional = sum(
            param.kind == inspect.Parameter.POSITIONAL_ONLY for param in params.values()
        )
        new_arg_name = list(params)[n_positional - 1]
        is_method = next(iter(params), None) == "self"

        @wraps(func)
        def wrapper(*args: Any, **kwargs: Any) -> T:
            name = func.__name__  # ty: ignore[missing-attribute]
            if is_method and args:
                name = f"{type(args[0]).__name__}.{name}"
            # without this check, **kwargs would swallow the new name
            if new_arg_name in kwargs:
                raise TypeError(
                    f"{name}() got some positional-only arguments passed as "
                    f"keyword arguments: {new_arg_name!r}"
                )
            if old_arg_name in kwargs:
                if len(args) >= n_positional:
                    raise TypeError(
                        f"{name}() got multiple values for argument {old_arg_name!r}"
                    )
                msg = (
                    f"Passing {old_arg_name!r} as a keyword argument to {name} "
                    f"is deprecated. {future_version_msg(klass.version())} it "
                    "must be passed positionally."
                )
                warnings.warn(msg, klass, stacklevel=find_stack_level())
                args = (*args, kwargs.pop(old_arg_name))
            return func(*args, **kwargs)

        return cast("Callable[P, T]", wrapper)

    return decorate


# Substitution and Appender are derived from matplotlib.docstring (1.1.0)
# module https://matplotlib.org/users/license.html


class Substitution:
    """
    A decorator to take a function's docstring and perform string
    substitution on it.

    This decorator should be robust even if func.__doc__ is None
    (for example, if -OO was passed to the interpreter)

    Usage: construct a docstring.Substitution with a sequence or
    dictionary suitable for performing substitution; then
    decorate a suitable function with the constructed object. e.g.

    sub_author_name = Substitution(author='Jason')

    @sub_author_name
    def some_function(x):
        "%(author)s wrote this function"

    # note that some_function.__doc__ is now "Jason wrote this function"

    One can also use positional arguments.

    sub_first_last_names = Substitution('Edgar Allen', 'Poe')

    @sub_first_last_names
    def some_function(x):
        "%s %s wrote the Raven"
    """

    def __init__(self, *args: object, **kwargs: object) -> None:
        from pandas.errors import Pandas4Warning

        warnings.warn(
            "Substitution is deprecated and will be removed in a future version.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        if args and kwargs:
            raise AssertionError("Only positional or keyword args are allowed")

        self.params: tuple[object, ...] | dict[str, object] = args or kwargs

    def __call__(self, func: F) -> F:
        func.__doc__ = func.__doc__ and func.__doc__ % self.params
        return func

    def update(self, *args: object, **kwargs: object) -> None:
        """
        Update self.params with supplied args.
        """
        if isinstance(self.params, dict):
            self.params.update(*args, **kwargs)


class Appender:
    """
    A function decorator that will append an addendum to the docstring
    of the target function.

    This decorator should be robust even if func.__doc__ is None
    (for example, if -OO was passed to the interpreter).

    Usage: construct a docstring.Appender with a string to be joined to
    the original docstring. An optional 'join' parameter may be supplied
    which will be used to join the docstring and addendum. e.g.

    add_copyright = Appender("Copyright (c) 2009", join='\n')

    @add_copyright
    def my_dog(has='fleas'):
        "This docstring will have a copyright below"
        pass
    """

    addendum: str | None

    def __init__(self, addendum: str | None, join: str = "", indents: int = 0) -> None:
        from pandas.errors import Pandas4Warning

        warnings.warn(
            "Appender is deprecated and will be removed in a future version.",
            Pandas4Warning,
            stacklevel=find_stack_level(),
        )
        if indents > 0:
            self.addendum = indent(addendum, indents=indents)
        else:
            self.addendum = addendum
        self.join = join

    def __call__(self, func: T) -> T:
        func.__doc__ = func.__doc__ if func.__doc__ else ""  # ty: ignore[truthiness-test-of-none-union]
        self.addendum = self.addendum if self.addendum else ""  # ty: ignore[truthiness-test-of-none-union]
        docitems = [func.__doc__, self.addendum]
        func.__doc__ = dedent(self.join.join(docitems))
        return func


def indent(text: str | None, indents: int = 1) -> str:
    if not text or not isinstance(text, str):  # ty: ignore[redundant-condition-strict, truthiness-test-of-none-union]
        return ""
    jointext = "".join(["\n"] + ["    "] * indents)
    return jointext.join(text.split("\n"))


__all__ = [
    "Appender",
    "Substitution",
    "cache_readonly",
    "deprecate",
    "deprecate_kwarg",
    "deprecate_nonkeyword_arguments",
    "future_version_msg",
]


def set_module(module: str | None) -> Callable[[F], F]:
    """Private decorator for overriding __module__ on a function or class.

    Example usage::

        @set_module("pandas")
        def example():
            pass


        assert example.__module__ == "pandas"
    """

    def decorator(func: F) -> F:
        if module is not None:
            if isinstance(func, type):
                # Store the original module for classes to ensure the docs build
                # can resolve the true source location after re-exporting
                try:
                    func._module_source = func.__module__  # type: ignore[attr-defined]  # ty: ignore[invalid-assignment]
                except AttributeError:
                    pass

            func.__module__ = module
        return cast("F", func)  # type: ignore[redundant-cast]  # ty: ignore[redundant-cast]

    return decorator
