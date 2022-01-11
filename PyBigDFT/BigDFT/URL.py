
class Flags:
    """
    Basic but flexible handler for terminal command flags

    Arguments:
        initial_flags (str):
            initial base flags to be used and modified if needed
    """

    def __init__(self, initial_flags: str = ''):

        self.flags = initial_flags

    def __repr__(self):
        return f'Flags({self.flags})'

    def __add__(self, other):
        self._flags = self._flags + other.strip('-')

    def __iadd__(self, other):
        self.__add__(other)
        return self

    def __sub__(self, other):
        """
        Subtract unique flags in other once.

        >>> f = Flags('aaa')
        >>> f -= 'a'
        >>> f.flags
        >>> '-aa'
        """
        for char in ''.join(set(other)):
            self._flags = self._flags.replace(char, '', 1)

    def __isub__(self, other):
        self.__sub__(other)
        return self

    @property
    def flags(self):
        """Returns the fully qualified flags as a string"""
        if len(self._flags) == 0:
            return ''
        return '-' + self._flags

    @flags.setter
    def flags(self, inp):
        """Set the flags to the new input

        Arguments:
            inp (str):
                new flags to use (will overwrite old ones)
        """
        self._flags = inp.strip('-')


class URL:
    """container to store the connection info for a Remote run

    Arguments:
        user (str):
            username for the remote system
        host (str):
            host address of the remote system
        port (int/str):
            port to connect to for ssh tunnels
    """

    def __init__(self,
                 user: str = None,
                 host: str = None,
                 port: int = None,
                 rsync: str = ''):

        # connection details
        self._conn = {'user': user,
                      'host': host,
                      'port': port}

        self.rsync_flags = Flags(rsync)

    def __repr__(self):
        if self.local:
            return 'localhost'
        if self.is_tunnel:
            return f'URL(host={self.host}, port={self.port})'
        return f'URL(user={self.user}, host={self.host})'

    @classmethod
    def from_string(cls, string):
        """create a connection from a 'user@hostname' string"""

        user = string.split('@')[0]
        host = string.split('@')[1]

        return cls(user=user, host=host)

    @property
    def user(self):
        """username attribute"""
        return self._conn['user']

    @user.setter
    def user(self, user):
        """set the username attribute"""
        self._conn['user'] = user

    @property
    def host(self):
        """hostname attribute"""
        return self._conn['host']

    @host.setter
    def host(self, host):
        """set the hostname attribute"""
        self._conn['host'] = host

    @property
    def port(self):
        """port to connect to for tunnels"""
        return self._conn['port']

    @port.setter
    def port(self, port):
        """set the port attribute"""
        self._conn['port'] = port

    @property
    def rsync(self):
        return 'rsync ' + self.rsync_flags.flags


    @property
    def local(self):
        """attribute dictating if this is a 'local' connection"""
        # use the lack of a hostname to determine
        # as user and port can be either
        return self._conn['host'] is None

    @property
    def is_tunnel(self):
        """attribute dictating if we intend to connect to an ssh tunnel"""
        return self._conn['port'] is not None

    @property
    def ssh(self):
        """ssh command to used for this connection"""
        ret = ['ssh']
        if self.is_tunnel:
            ret.append(f'-p {self._conn["port"]}')
        else:
            ret.append(f'{self._conn["user"]}@')
        ret.append(f'{self._conn["host"]}')
        return ' '.join(ret)


if __name__ == '__main__':

    test = URL(rsync='auv')

    test.host = '127.0.0.10'
    test.port = 1800

    print(test)
    print(test.ssh)
    print(test.rsync)

    test.rsync_flags += 'b'
    print(test.rsync)
