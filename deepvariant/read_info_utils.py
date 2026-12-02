# Copyright 2026 Google LLC.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions
# are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright
#    notice, this list of conditions and the following disclaimer in the
#    documentation and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from this
#    software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.
"""Utility functions for working with read info."""


def has_info(read, key):
  if hasattr(read, 'info'):
    info = read.info
    if key in info:
      val = info[key]
      # Protobuf: has .values
      if hasattr(val, 'values'):
        return len(val.values) > 0
      # ReadStruct: is a list
      return len(val) > 0
  return False


def get_info_int(read, key, index=0):
  val = read.info[key]
  if hasattr(val, 'values'):
    return val.values[index].int_value
  return val[index].int_value


def get_info_string(read, key, index=0):
  val = read.info[key]
  if hasattr(val, 'values'):
    return val.values[index].string_value
  return val[index].string_value


def clear_info(read, key):
  try:
    # If it's a ReadStruct, it might have a clear_info method if we added it
    if hasattr(read, 'clear_info'):
      read.clear_info(key)
    else:
      if key in read.info:
        del read.info[key].values[:]
  except AttributeError:
    pass


def add_info_int(read, key, value):
  if hasattr(read, 'add_info_int'):
    read.add_info_int(key, value)
  else:
    read.info[key].values.add(int_value=value)


def add_info_string(read, key, value):
  if hasattr(read, 'add_info_string'):
    read.add_info_string(key, value)
  else:
    read.info[key].values.add(string_value=value)


def copy_info(dest_read, src_read, key):
  if hasattr(dest_read, 'set_info'):
    dest_read.set_info(key, src_read.get_info_values(key))
  else:
    dest_read.info[key].CopyFrom(src_read.info[key])
