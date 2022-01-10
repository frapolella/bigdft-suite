
class URL:
    """container to store the connection info for a Remote run

    Arguments:
        username (str):
            username for the remote system
        hostname (str):
            host address of the remote system
    """

    def __init__(self,
                 username: str = None,
                 hostname: str = None):

        self._user = username
        self._host = hostname

    def __repr__(self):
        return self._user + '@' + self._host

    @classmethod
    def from_string(cls, string):
        """create a connection from a 'user@hostname' string"""

        user = string.split('@')[0]
        host = string.split('@')[1]

        return cls(username=user, hostname=host)

    @property
    def username(self):
        return self._user

    @property
    def hostname(self):
        return self._host


if __name__ == '__main__':

    test = URL('pi', '192.168.0.17')

    print(test)
