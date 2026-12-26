from cclib.method.calculationmethod import Method


def test_method_logging():
    data = object()
    first = Method(data)
    try:
        second = Method(data)
        assert first.logger is second.logger
        assert len(second.logger.handlers) == 1
    finally:
        for handler in first.logger.handlers[:]:
            first.logger.removeHandler(handler)
            handler.close()
