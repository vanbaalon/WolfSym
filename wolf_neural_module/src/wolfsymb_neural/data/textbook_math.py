"""Restricted, non-executing arithmetic LaTeX reader for static book statements.

Unsupported commands, equations, function calls and ambiguous notation fail.
The result goes through parse_written so divisors survive core normalization.
"""
import re

VERSION='textbook-arithmetic-latex/1'
IGNORED={'left','right','displaystyle','textstyle','big','Big','bigl','bigr','Bigl','Bigr'}


def tokens(text):
    if not isinstance(text,str) or len(text.encode())>65536:raise ValueError('math byte limit')
    if re.search(r'(?:\b(?:sin|cos|tan|log|ln|exp)|[fgh])\s*\(',text):raise ValueError('unsupported function notation')
    result=[];i=0
    while i<len(text):
        c=text[i]
        if c.isspace():i+=1;continue
        if c=='\\':
            match=re.match(r'\\([A-Za-z]+|[,;! ])',text[i:])
            if not match:raise ValueError('unsupported escape')
            name=match[1];i+=len(match[0])
            if name in IGNORED or name in {',',';','!',' '}:continue
            if name in {'frac','dfrac','tfrac'}:result.append('FRAC')
            elif name in {'cdot','times'}:result.append('*')
            elif name=='div':result.append('/')
            else:raise ValueError('unsupported command: '+name)
            continue
        if c.isascii() and c.isdigit():
            match=re.match(r'[0-9]+',text[i:]);result.append(match[0]);i+=len(match[0]);continue
        if c in 'abcdefghijklmnopqrstuvwxyz':result.append(c);i+=1;continue
        if c in '+-*/^{}()[]':result.append(c);i+=1;continue
        raise ValueError('unsupported math character')
    if len(result)>20000:raise ValueError('math token limit')
    return result+['END']


class Reader:
    def __init__(self,text):self.items=tokens(text);self.index=0;self.depth=0
    def peek(self):return self.items[self.index]
    def pop(self,expected=None):
        item=self.peek()
        if expected is not None and item!=expected:raise ValueError('expected '+expected)
        if item=='END':raise ValueError('incomplete math')
        self.index+=1;return item
    def group(self):
        opening=self.pop()
        if opening not in '{([':raise ValueError('required math group')
        closing={'{':'}','(':')','[':']'}[opening]
        self.depth+=1
        if self.depth>64:raise ValueError('math depth limit')
        value=self.sum();self.pop(closing);self.depth-=1;return value
    def atom(self):
        item=self.peek()
        if item in {'{','(','['}:return '('+self.group()+')'
        if item=='FRAC':
            self.pop();num=self.group();den=self.group();return '(('+num+')/('+den+'))'
        if item.isascii() and (item.isdigit() or (len(item)==1 and item.islower())):return self.pop()
        raise ValueError('expected arithmetic atom')
    def power(self):
        value=self.atom()
        if self.peek()=='^':
            self.pop();grouped=self.peek()=='{'
            if grouped:self.pop('{')
            sign=self.pop() if self.peek() in {'+','-'} else ''
            exponent=self.pop()
            if not exponent.isdigit() or int(exponent)>256:raise ValueError('literal bounded integer exponent required')
            if not grouped and (sign or len(exponent)>1):raise ValueError('multi-token TeX exponent requires braces')
            if grouped:self.pop('}')
            value='('+value+')^('+sign+exponent+')'
        return value
    def unary(self):
        if self.peek() in {'+','-'}:
            sign=self.pop()
            # Keep recursion bounded even for adversarial strings of signs.
            if self.peek() in {'+','-'}:raise ValueError('repeated unary signs')
            return '('+sign+self.power()+')'
        return self.power()
    def product(self):
        value=self.unary()
        while True:
            item=self.peek()
            if item in {'*','/'}:
                op=self.pop();value='('+value+op+self.unary()+')'
                next_=self.peek()
                if op=='/' and (next_ in {'FRAC','{','(','['} or next_.isdigit() or (len(next_)==1 and next_.islower())):
                    raise ValueError('ambiguous slash followed by implicit multiplication')
            elif item in {'FRAC','{','(','['} or item.isdigit() or (len(item)==1 and item.islower()):
                if item=='FRAC' and self.items[self.index-1].isdigit():raise ValueError('ambiguous mixed fraction requires explicit operator')
                if re.search(r'\b[fgh]\s*$',value) and item=='(':raise ValueError('ambiguous function application')
                value='('+value+'*'+self.unary()+')'
            else:return value
    def sum(self):
        value=self.product()
        while self.peek() in {'+','-'}:
            op=self.pop()
            if self.peek() in {'+','-'}:raise ValueError('adjacent signs require parentheses')
            value='('+value+op+self.product()+')'
        return value


def written(text):
    reader=Reader(text);result=reader.sum()
    if reader.peek()!='END':raise ValueError('trailing or ambiguous math')
    return result


def parse(text):
    from .authored_extra_families import parse_written
    representation=written(text)
    value,domain=parse_written(representation)
    return value,domain,representation
